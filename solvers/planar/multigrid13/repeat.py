"""Reuse tests. Two pre-existing snapshots give known fields and coefficients."""
from motion import *
from change import load_array
import h5py

def read_p(data,n):
    with h5py.File(data,'r') as f:
        g=f['results/1/phase-1/cells/SV_P']
        off=min(int(x.attrs['minId'][0]) for x in g.values())-1
        x=load_array(g,n,np.float64,start=off,fill=np.nan)
        assert np.isfinite(x).all()
        return x

def replay(a):
    assert not a.dest.exists()
    A,x,src=load(a.matrix,a.far)
    file=lambda k,kind:a.checkpoints/('step%08d.%s.h5'%(k,kind))
    cas,dat=file(104,'cas'),file(104,'dat')
    newcas,newdat=file(105,'cas'),file(105,'dat')
    assert digest(cas)==src['flow_case_sha256'] and digest(dat)==src['flow_data_sha256']
    src.update(precision=digest(Path(__file__).with_name('precision.py')),
               motion=digest(Path(__file__).with_name('motion.py')),
               change=digest(Path(__file__).with_name('change.py')),
               repeat=digest(Path(__file__)),case105=digest(newcas),data105=digest(newdat))
    geom=geometry(cas)
    assert all(np.array_equal(u,v) for u,v in zip(geom,geometry(newcas)))
    assert np.array_equal(x,read_p(dat,len(x)))
    y=read_p(newdat,len(x))
    values=phase_values(newdat,len(x))
    t=clock();B=assemble(geom,*values);assembly=clock()-t
    assert np.array_equal(A.indices,B.indices) and np.array_equal(A.indptr,B.indptr)
    changed=int(np.count_nonzero(A.data!=B.data))
    assert changed>0 and np.max(abs(x-y))>0.
    out=dict(inputs=src,changed_nnz=changed,pchange_max_Pa=float(np.max(abs(x-y))),
             assembly105_s=assembly,events=[],description='Start each solve from zero, manufacture b from known field')
    del geom,values,x
    guard();t=clock();old=Hierarchy(A);out['setup104_s']=clock()-t
    for target,mat in [('A104_new_rhs_full',A),('A104_new_rhs_reuse',A),
                       ('A105_new_matrix_update',B),('A105_new_matrix_full',B)]:
        guard();gc.collect()
        t=clock()
        if target.endswith('reuse'):V=old
        elif target.endswith('update'):V=refresh(old,B)
        else:V=Hierarchy(mat)
        M=V.asop()
        setup=clock()-t
        row=dict(label=target,setup_s=setup,desc=V.describe())
        row.update(time_solve(mat,y,M))
        row['elapsed_s']=setup+row['solve_s']
        out['events'].append(row);write(a.dest,out)
        print(target,setup,row['elapsed_s'],row['iterations'],row['raw'],row['max_Pa'],peak(),flush=True)
        if not row['success']:raise ArithmeticError('true residual')
        del M,V
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('matrix',type=Path);ap.add_argument('far',type=Path)
    ap.add_argument('dest',type=Path);ap.add_argument('checkpoints',type=Path)
    replay(ap.parse_args())
