"""Validate a recursive PCG solve of a pressure matrix with a known solution."""
import os,time,ctypes,sys,hashlib,json,argparse
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
if os.name=='nt':
    if not ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1),0x4000):
        raise OSError('cannot set low priority')

def guard():
    if os.name!='nt':return
    start=time.perf_counter()
    while True:
        a=(ctypes.c_ulonglong*8)();a[0]=64
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(a)):raise OSError('memory query')
        if a[4]>1.6e9:return
        if time.perf_counter()-start>500:raise TimeoutError('not enough available commit')
        time.sleep(3.)

guard()
import psutil,numpy as np,scipy
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import cg
from vcycle import Hierarchy
clock=time.perf_counter

def peak():
    p=psutil.Process().memory_info()
    mass=max(p.rss,getattr(p,'peak_wset',0),getattr(p,'peak_pagefile',0))
    if mass>580e6:raise MemoryError('memory ceiling')
    return round(mass/1.e6,2)

def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def load(matrix,far):
    src=json.loads(matrix.with_suffix('.json').read_bytes())
    grid=json.loads((far/'check.json').read_bytes())
    assert grid['cas']==src['flow_case_sha256'] and grid['dat']==src['flow_data_sha256']
    assert digest(matrix)==src['output_sha256'] and grid['step']==104
    with np.load(matrix) as f:
        ref=f['x'];n=len(ref)
        A=csr_matrix((f['a'],f['cols'],f['rows']),shape=(n,n))
    assert np.isfinite(A.data).all() and np.isfinite(ref).all()
    assert np.max(np.abs((A-A.T).data),initial=0.)==0.
    src.update(pitch=grid['pitch'],bench=digest(Path(__file__)),hierarchy=digest(Path(__file__).with_name('vcycle.py')),
               python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__)
    return A,ref,src

def pcg(A,b,M,rtol=2.e-10,inner=2.e-12,limit=800):
    norm=np.linalg.norm;bn=norm(b);assert bn>0.
    start=clock();cpu=time.process_time()
    count=0;trace=[];checks=[]
    x=np.zeros(len(b))
    residual=b
    for correction in range(5):
        def monitor(y):
            nonlocal count
            count+=1
            if count%25==0:
                trace.append([count,float(norm(b-A@(x+y))/bn)])
        add,status=cg(A,residual,atol=inner*bn,rtol=0.,M=M,maxiter=limit-count,callback=monitor)
        x+=add
        residual=b-A@x
        true=float(norm(residual)/bn)
        checks.append([count,true])
        if status!=0 or true<=rtol or count>=limit:break
    elapsed=clock()-start
    return x,dict(it=count,solve_s=elapsed,solve_cpu=time.process_time()-cpu,rtol=rtol,
                  internal_rtol=inner,true_residual=true,status=int(status),sampled=trace,
                  checks=checks,pass_residual=bool(status==0 and true<=rtol))

def audit(A,b,M,ref,inner=2.e-12):
    x,info=pcg(A,b,M,inner=inner)
    err=x-ref
    info.update(max_Pa=float(np.max(np.abs(err))),rms_Pa=float(np.linalg.norm(err)/np.sqrt(len(err))),
                rel_P=float(np.linalg.norm(err)/np.linalg.norm(ref)),
                peak_gap_Pa=float(abs(x.max()-ref.max())),low_gap_Pa=float(abs(x.min()-ref.min())),
                peak_MB=peak())
    return info

def write(dest,obj):
    tmp=dest.with_suffix('.partial')
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
    os.replace(tmp,dest)

def execute(matrix,far,dest,mode):
    assert not dest.exists()
    A,ref,source=load(matrix,far)
    b=A@ref;guard()
    style='direct' if mode.startswith('d') else 'aggregate'
    sweeps=2 if mode.endswith('2') else 1
    start=clock();tc=time.process_time()
    engine=Hierarchy(A,style,sweeps=sweeps)
    M=engine.asop();setup=clock()-start
    meta=dict(source=source,setup_s=setup,setup_cpu=time.process_time()-tc,solver=engine.describe())
    print('setup',setup,meta['solver'],peak(),flush=True)
    result=audit(A,b,M,ref)
    result['total_s']=result['solve_s']+setup
    result['coarsest_calls']=engine.calls
    assert result['it']==engine.calls
    meta['first']=result
    write(dest,meta)
    print('solved',result['total_s'],result['it'],result['true_residual'],result['max_Pa'],flush=True)
    if not result['pass_residual']:raise ArithmeticError('true residual failed')
    if mode.startswith('r'):
        # Three new right hand sides on the exact same coefficient matrix.
        extra=[]
        for k in (1,2,3):
            refi=np.roll(ref,k)
            obj=audit(A,A@refi,M,refi)
            extra.append(obj)
            meta['other_rhs']=extra
            write(dest,meta)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('matrix',type=Path)
    ap.add_argument('far',type=Path)
    ap.add_argument('dest',type=Path)
    ap.add_argument('mode',choices=['d','d2','a','a2','r','r2'])
    opt=ap.parse_args()
    execute(opt.matrix,opt.far,opt.dest,opt.mode)
