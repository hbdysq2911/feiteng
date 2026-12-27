"""Replay an executed b24 controller log, re-read saved CFF data and check the cell T law."""
from b24 import *
import h5py,numpy as np
from native_readback import read_mesh,dense,paired
def audit(file):
    m=json.loads(file.read_text("utf8"))
    if m['status']!='completed' or m['build']!=native.BUILD:raise ValueError("Wrong build or run status")
    log=m['attempts'][-1]
    trn=(Path(log['run'])/'logs/fluent.trn').read_text('utf8',errors='replace')
    spans=trn.split('Updating solution at time level N...')[1:]
    if len(spans)!=len(log['blocks']):raise ValueError("Step count mismatch")
    cases=[]
    for text,b in zip(spans,log['blocks']):
        checked,_=verify(text,b['start'],b['end'],b['dt_s'])
        if checked['co_source']>m['settings']['source_limit']:raise ValueError('source Co')
        if 'saved' in b:
            path=Path(b['saved'])
            rb=closure_readback(path,'tanasawa-ml')
            if rb['absolute_raw_to_applied_macro_difference_kg_s']>1e-20 or rb['absolute_raw_to_applied_film_difference_kg_s']>1.e-20:
                raise ValueError('rate mismatch')
            mesh=read_mesh(path)
            with h5py.File(paired(path),'r') as h:
                udm=dense(h["results/1/phase-1/cells/SV_UDM_I"],len(mesh.fluid))[mesh.fluid]
            test=.12196238460574935*udm[:,65]*(udm[:,66]-udm[:,70])
            relative=float(np.max(abs(test-udm[:,27]))/max(1e-30,np.max(abs(udm[:,27]))))
            if relative>1.e-9:raise ArithmeticError(('cell law error',relative))
            cases.append(dict(last=b['end'],readback=rb,rate_max_relative=relative))
    return dict(build=m['build'],accepted=len(spans),case_checks=cases)
if __name__=='__main__':
    for path in sys.argv[1:]:
        print(json.dumps(audit(Path(path)),ensure_ascii=True))
