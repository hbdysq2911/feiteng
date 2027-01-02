"""Frozen B6 surrogate pressure system. No simulation advance or Fluent manipulation."""
import os,ctypes,time,json,sys,hashlib,gc,argparse,statistics
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
def guard():
    if os.name!='nt':return
    start=time.perf_counter()
    while True:
        a=(ctypes.c_ulonglong*8)(); a[0]=64
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(a)):raise OSError('memory status')
        if a[4]>1.6e9:break
        if time.perf_counter()-start>295:raise RuntimeError('insufficient memory for benchmark')
        time.sleep(3)
if os.name=='nt':
    kernel=ctypes.windll.kernel32
    if not kernel.SetPriorityClass(ctypes.c_void_p(-1),0x4000):raise OSError('process priority')
guard()
import psutil
import numpy as np
import scipy
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import LinearOperator,cg
clock=time.perf_counter
def mem():
    m=psutil.Process().memory_info()
    size=max(m.rss,getattr(m,'peak_wset',0),getattr(m,'peak_pagefile',0))
    if size>440e6:raise MemoryError('test limit')
    return round(size/1.e6,2)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def setup(A,n,far,mode):
    inv=1./A.diagonal()
    if mode=='jac':return LinearOperator((n,n),matvec=lambda v:inv*v,dtype='f8'),{}
    if mode in ('add0','sym0'):
        from basis import direct
        return direct(A,inv,np.arange(n,dtype='i4'),A,mem,mode[:-1])
    with np.load(far/'parents.npz') as f:
        pool=f['cell_map'];extra=n-len(pool);assert extra>0
        idx=np.r_[np.arange(extra,dtype='i4'),pool+extra]
    n2=int(idx.max())+1
    unit=csr_matrix((np.ones(n),idx,np.arange(n+1,dtype='i4')),shape=(n,n2))
    P=unit
    R=P.T.tocsr();Ac=(R@(A@P)).tocsr()
    Ac.sort_indices()
    invc=1./Ac.diagonal()
    assert np.all(invc>0) and n2<n
    info=dict(nc=n2,nnz=Ac.nnz)
    if mode in ('sym','add'):
        from basis import direct
        return direct(A,inv,idx,Ac,mem,mode)
    if mode=='pair':
        # Symmetric additive subspace correction, coarse Jacobi.
        def mult(v):
            c=np.bincount(idx,v)
            return inv*v+(invc*c)[idx]
    else:raise ValueError(mode)
    return LinearOperator((n,n),matvec=mult,dtype='f8'),info
def execute(matrix,far,dest,mode,rtol):
    report=json.loads(matrix.with_suffix('.json').read_bytes())
    meshes=json.loads((far/'check.json').read_bytes())
    assert meshes['cas']==report['flow_case_sha256'] and meshes['dat']==report['flow_data_sha256']
    assert sha(matrix)==report['output_sha256'] and meshes['step']==104
    with np.load(matrix) as f:
        ref=f['x'];n=len(ref)
        A=csr_matrix((f['a'],f['cols'],f['rows']),shape=(n,n))
    b=A@ref
    assert np.max(np.abs((A-A.T).data),initial=0.)==0.
    norm=np.linalg.norm;bn=norm(b);assert bn>0.
    guard()
    t=clock();M,info=setup(A,n,far,mode);sec=clock()-t
    print('ready',mode,n,info,sec,mem(),flush=True)
    it=0;hist=[]
    def observe(v):
        nonlocal it
        it+=1
        if it%100==0:hist.append([it,float(norm(b-A@v)/bn)])
        if it%500==0:print(it,hist[-1][1],clock()-t,mem(),flush=True)
    t=clock();ct=time.process_time()
    sol,status=cg(A,b,M=M,x0=np.zeros(n),rtol=rtol*.5,atol=0.,maxiter=12000,callback=observe)
    # A strongly conditioned pressure graph can produce a gap between
    # the recursively updated and true residual. Work on the defect if
    # the recomputed full-grid residual fails the common tolerance.
    defect=b-A@sol
    corrections=[[it,float(norm(defect)/bn)]]
    for _ in range(6):
        if status!=0 or corrections[-1][1]<=rtol or it>=12000:break
        def observe_correction(v):
            nonlocal it
            it+=1
            if it%100==0:hist.append([it,float(norm(b-A@(sol+v))/bn)])
        x,status=cg(A,defect,M=M,rtol=0.,atol=rtol*.125*bn,maxiter=12000-it,callback=observe_correction)
        sol+=x
        defect=b-A@sol
        corrections.append([it,float(norm(defect)/bn)])
    err=sol-ref;rel=float(norm(defect)/bn);elapsed=clock()-t;cpu=time.process_time()-ct
    passed=status==0 and rel<=rtol
    obj=dict(mode=mode,corrections=corrections,pitch=meshes['pitch'],n=n,info=info,seconds=elapsed,process_s=cpu,setup_s=sec,total_s=sec+elapsed,iterations=it,rtol=rtol,true_residual=rel,relative_p_error=float(norm(err)/norm(ref)),max_Pa=float(np.abs(err).max()),rms_Pa=float(norm(err)/n**.5),success=passed,status=status,peak_MB=mem(),sampled_true_residual=hist,matrix=sha(matrix),parents=sha(far/'parents.npz'),basis=sha(Path(__file__).with_name('basis.py')),generator=sha(Path(__file__)),numpy=np.__version__,scipy=scipy.__version__)
    dest.write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf8')
    print('done',mode,elapsed,it,rel,passed,flush=True)
    if not passed:raise ArithmeticError('target not reached')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('matrix',type=Path)
    ap.add_argument('parents',type=Path)
    ap.add_argument('dest',type=Path)
    ap.add_argument('method')
    ap.add_argument('--rtol',type=float,default=1.e-9)
    a=ap.parse_args()
    execute(a.matrix,a.parents,a.dest,a.method,a.rtol)
