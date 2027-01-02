"""Accurate fine-grid residual by compensated products and sums in FP64."""
from bench import *
import importlib.util

def product(A,x):
    """Return a high and a low contribution to each row, in binary64."""
    a=A.indptr
    width=int(np.diff(a).max())
    if width>4:raise ValueError('requires a triangle-neighbour matrix')
    high=np.zeros_like(x);low=np.zeros_like(x)
    for k in range(width):
        off=a[:-1]+k
        good=off<a[1:]
        jj=np.where(good,off,0)
        left=np.where(good,A.data[jj],0.)
        right=x[A.indices[jj]]
        mul=left*right
        # Dekker splitting, with 27-bit split. Inputs are normal CFD values.
        v=134217729.*left;lh=v-(v-left);ll=left-lh
        v=134217729.*right;rh=v-(v-right);rl=right-rh
        err=((lh*rh-mul)+lh*rl+ll*rh)+ll*rl
        s=high+mul;d=s-high
        low+=err+((high-(s-d))+(mul-d))
        high=s
    return high,low

def solve(A,hi,lo,M,inner=1.e-10,final=2.e-15,maxiters=900):
    # No reference solution is passed to this routine.
    norm=np.linalg.norm;scale=norm(hi);assert scale>0
    x=np.zeros(A.shape[0]);defect=hi
    histories=[];count=0;check=[]
    for rep in range(4):
        bound=inner if rep==0 else final
        def callback(y):
            nonlocal count
            count+=1
            if count%50==0:histories.append([count,float(norm(hi-A@(x+y))/scale)])
        dx,info=cg(A,defect,M=M,rtol=0.,atol=scale*bound,maxiter=maxiters-count,callback=callback)
        x+=dx
        y,h=product(A,x)
        defect=(hi-y)+(lo-h)
        err=float(norm(defect)/scale)
        real=float(norm(hi-A@x)/scale)
        check.append([count,real,err])
        if info!=0 or count>=maxiters or (rep and real<=2.e-10):break
    return x,dict(iterations=count,raw=real,compensated=err,sampled=histories,
                  checkpoints=check,success=bool(info==0 and real<=2.e-10),status=int(info))

def reference(A,far,basis):
    # Load the existing stage-12 two-level implementation unchanged.
    spec=importlib.util.spec_from_file_location('stage12_two_level',basis)
    lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
    with np.load(far/'parents.npz') as f:
        group=f['cell_map'];offset=A.shape[0]-len(group);assert offset>0
        labels=np.r_[np.arange(offset,dtype='i4'),group+offset]
    G=lib.tentative(labels)
    K=(G.T@(A@G)).tocsr()
    K.sort_indices()
    return lib.direct(A,1./A.diagonal(),labels,K,peak,'sym')

def make(A,far,basis,kind):
    if kind=='sym':return reference(A,far,basis)
    V=Hierarchy(A,'aggregate' if kind=='agg' else 'direct',sweeps=2 if kind=='double' else 1)
    return V.asop(),V.describe()

def time_solve(A,ref,M,accurate=True):
    b=A@ref
    start=clock()
    hi,lo=product(A,ref)
    if not np.array_equal(b,hi):raise ArithmeticError('high part differs from CSR b')
    rhs_s=clock()-start
    if not accurate:lo.fill(0.)
    start=clock();cpu=time.process_time()
    x,result=solve(A,hi,lo,M)
    elapsed=clock()-start
    gap=x-ref
    result.update(solve_s=elapsed,solve_cpu=time.process_time()-cpu,rhs_s=rhs_s,
                  max_Pa=float(np.max(abs(gap))),rms_Pa=float(np.linalg.norm(gap)/np.sqrt(len(gap))),
                  peak_gap_Pa=float(abs(x.max()-ref.max())),low_gap_Pa=float(abs(x.min()-ref.min())),
                  rel_P=float(np.linalg.norm(gap)/np.linalg.norm(ref)),peak_MB=peak())
    return result

def test(a):
    if a.dest.exists():raise FileExistsError(str(a.dest))
    A,x,src=load(a.matrix,a.far)
    src.update(precision=digest(Path(__file__)),basis=digest(a.basis),parents=digest(a.far/'parents.npz'))
    guard()
    start=clock();cpu=time.process_time()
    M,desc=make(A,a.far,a.basis,a.method)
    setup=clock()-start
    obj=dict(source=src,setup_s=setup,setup_cpu=time.process_time()-cpu,method=a.method,
             accurate_rhs=not a.raw_rhs,description=desc,records=[])
    print('ready',setup,desc,peak(),flush=True)
    for i in range(a.count):
        # RHS groups are independent, not a time integration.
        ref=x if not i else np.roll(x,i)
        stat=time_solve(A,ref,M,not a.raw_rhs)
        obj['records'].append(stat)
        write(a.dest,obj)
        print(i,stat['iterations'],stat['solve_s'],stat['raw'],stat['max_Pa'],stat['peak_MB'],flush=True)
        if not stat['success']:raise ArithmeticError('raw residual failed')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('matrix',type=Path);ap.add_argument('far',type=Path)
    ap.add_argument('dest',type=Path);ap.add_argument('basis',type=Path)
    ap.add_argument('method',choices=['sym','direct','double','agg'])
    ap.add_argument('--count',type=int,default=1)
    ap.add_argument('--raw-rhs',action='store_true')
    test(ap.parse_args())
