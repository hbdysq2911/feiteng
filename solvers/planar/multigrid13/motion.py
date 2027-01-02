"""Frozen-frame coefficient updates on the original physical grid. No time advance."""
from precision import *
from change import geometry,assemble,phase_values
import gc
from scipy.sparse.linalg import splu
from vcycle import damping

def refresh(V,A):
    # Deliberately keep only intergrid transfers. Recompute every operator.
    for i in range(len(V.P)):
        V.mats[i]=A
        V.weights[i]=damping(A)
        K=(V.R[i]@(A@V.P[i])).tocsr()
        A=((K+K.T)*.5).tocsr()
        A.eliminate_zeros();A.sort_indices()
    V.mats[-1]=A
    V.lu=splu(A.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options=dict(SymmetricMode=True))
    if np.any(V.lu.U.diagonal()<=0):raise ArithmeticError('nonpositive coarse diagonal')
    return V

def trial(a):
    assert not a.dest.exists()
    base,p,src=load(a.matrix,a.far)
    cas=a.case;dat=cas.with_name(cas.name.replace('.cas.h5','.dat.h5'))
    assert digest(cas)==src['flow_case_sha256'] and digest(dat)==src['flow_data_sha256']
    src.update(precision=digest(Path(__file__).with_name('precision.py')),motion=digest(Path(__file__)),
               change=digest(Path(__file__).with_name('change.py')),frames=digest(a.frames),
               basis=digest(a.basis),parents=digest(a.far/'parents.npz'))
    with np.load(a.frames,allow_pickle=False) as f:
        assert str(f['cas_sha'].item())==src['flow_case_sha256'] and str(f['dat_sha'].item())==src['flow_data_sha256']
        series=f['alpha'][a.frameset].copy();labels=f['labels'][a.frameset].tolist()
    t=clock()
    geom=geometry(cas)
    inputs=phase_values(dat,len(p))
    check=assemble(geom,*inputs)
    for key in ('indices','indptr','data'):assert np.array_equal(getattr(check,key),getattr(base,key)),key
    del check,base
    out=dict(inputs=src,mesh_prepare_s=clock()-t,events=[],mode=a.test,known='original pressure field, changed matrix and manufactured RHS')
    print('verified',len(p),peak(),flush=True)
    V=None
    for ix,label,alpha in zip(a.frameset,labels,series):
        guard()
        t=clock();A=assemble(geom,alpha,inputs[1],inputs[2]);assembly=clock()-t
        item=dict(frame=int(ix),label=label,assembly_s=assembly,sha=hashlib.sha256(A.data.tobytes()).hexdigest(),
                  min_alpha=float(alpha.min()),max_alpha=float(alpha.max()),mixed=int(((alpha>0)&(alpha<1)).sum()))
        out['events'].append(item)
        gc.collect()
        t=clock();tc=time.process_time()
        if a.test=='motionreuse':
            if V is None:V=Hierarchy(A)
            else:V=refresh(V,A)
            M=V.asop();desc=V.describe()
        else:
            M,desc=make(A,a.far,a.basis,'sym' if a.test=='motionsym' else 'direct')
        item.update(setup_s=clock()-t,setup_cpu=time.process_time()-tc,hierarchy=desc)
        print('setup',label,item['setup_s'],peak(),flush=True)
        obj=time_solve(A,p,M)
        item.update(obj)
        item['elapsed_s']=assembly+item['setup_s']+obj['solve_s']
        write(a.dest,out)
        print(label,obj['iterations'],item['elapsed_s'],obj['max_Pa'],obj['raw'],peak(),flush=True)
        if not obj['success']:raise ArithmeticError('failed true residual')
        del M,A
        gc.collect()
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('matrix',type=Path);ap.add_argument('far',type=Path)
    ap.add_argument('dest',type=Path);ap.add_argument('case',type=Path)
    ap.add_argument('frames',type=Path)
    ap.add_argument('test',choices=['motionsym','motionmg','motionreuse'])
    ap.add_argument('basis',type=Path)
    ap.add_argument('--frameset',type=int,nargs='+',default=[2,3,6])
    trial(ap.parse_args())
