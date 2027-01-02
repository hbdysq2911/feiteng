"""Cross-check the step-104 source against the independent monitor."""
from pathlib import Path
import argparse,csv,hashlib,json

def audit(path,monitor):
    record=json.loads(path.read_bytes())
    assert len(record['records'])==2
    with monitor.open('r',encoding='utf-8-sig',newline='') as f:
        rows=[r for r in csv.DictReader(f) if int(r['step'])==104]
    assert len(rows)==1
    row=rows[0]
    assert float(row['film'])==0 and int(row['active_faces'])==0
    assert abs(float(row['dt_s'])-record['inputs']['dt_s'])<1.e-19
    value=float(row['evap'])-float(row['cond'])
    measured=record['diagnostics']['integrated_mdot_kg_s_m']
    relative=abs(value-measured)/abs(value)
    assert relative<1.e-10
    return dict(pitch=record['inputs']['pitch'],
                monitor_sha=hashlib.sha256(monitor.read_bytes()).hexdigest(),
                flux_sha=hashlib.sha256(path.read_bytes()).hexdigest(),
                report_kg_s_m=value,mesh_kg_s_m=measured,relative=relative,
                step=104,film=0,valid=record['valid'],speed=record.get('speed'))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('measured',type=Path)
    ap.add_argument('stage11',type=Path)
    ap.add_argument('output',type=Path)
    a=ap.parse_args()
    result=[audit(a.measured/f'p{j}flux.json',a.stage11/f'fast{j}/monitor.csv') for j in (2,3)]
    with a.output.open('x',encoding='utf8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(result)
