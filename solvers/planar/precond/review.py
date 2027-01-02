"""Compare only converged solves of the same frozen matrix and residual target."""
import json,sys
from pathlib import Path
def read(p):
    return json.loads(p.read_bytes())
def summarize(folder):
    result=[]
    for pitch in (2,3):
        records=[read(p) for p in sorted(folder.glob('p%d_*.json'%pitch))]
        if not records:continue
        ref=next((x for x in records if x['mode']=='jac' and x['success']),None)
        if not ref:continue
        for y in records:
            if not y['success']:continue
            assert (ref['matrix'],ref['parents'],ref['n'],ref['rtol'])==(y['matrix'],y['parents'],y['n'],y['rtol'])
            assert (ref['generator'],ref['basis'])==(y['generator'],y['basis'])
            assert y['true_residual']<=ref['rtol']
            result.append(dict(pitch=pitch,method=y['mode'],rows=y['n'],steps=y['iterations'],solver_seconds=y['seconds'],
                setup_seconds=y['setup_s'],one_rhs_s=y['total_s'],iteration_speed=ref['seconds']/y['seconds'],
                including_setup_speed=ref['total_s']/y['total_s'],cpu_s=y['process_s'],true_relative_residual=y['true_residual'],
                max_abs_Pa=y['max_Pa'],relative_l2=y['relative_p_error'],peak_MB=y['peak_MB']))
    return result
if __name__=='__main__':
    print(json.dumps(summarize(Path(sys.argv[1])),indent=2,allow_nan=False))
