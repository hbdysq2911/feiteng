"""Two-component pressure increment and explicit compensated residual for flux.py."""
from flux import *
from scipy.sparse.linalg import cg

def project(A,b,M):
    scale=np.linalg.norm(b)
    assert scale>0
    marks=[];count=0
    def add(x):
        nonlocal count
        count+=1
    x,flag=cg(A,b,M=M,rtol=1.e-10,atol=0.,maxiter=880,callback=add)
    if flag:raise ArithmeticError('initial PCG failed')
    marks.append(count)
    h,l=product(A,x)
    r=(b-h)-l
    y,flag=cg(A,r,M=M,rtol=0.,atol=2.e-15*scale,maxiter=900-count,callback=add)
    if flag:raise ArithmeticError('correction PCG failed')
    marks.append(count)
    # Error-free TwoSum. Retain the low part for subsequent projection.
    hi=x+y
    z=hi-x
    lo=(x-(hi-z))+(y-z)
    q,t=product(A,hi)
    u,v=product(A,lo)
    r=(((b-q)-t)-u)-v
    err=float(np.linalg.norm(r)/scale)
    fp64=float(np.linalg.norm(b-A@hi)/scale)
    return (hi,lo),dict(iterations=count,milestones=marks,residual_two_parts=err,
                  residual_rounded=fp64,success=err<=2.e-10,passes_rounded=fp64<=2.e-10,
                  max_hi_Pa=float(np.max(abs(hi))),max_lo_Pa=float(np.max(abs(lo))))

def run(a):
    assert not a.dest.exists()
    orig=json.loads(a.reference.read_bytes())
    src=orig['inputs'].copy()
    assert len(orig['records'])==2 and len(set(a.order))==2
    A,x,md=load(a.matrix,a.far)
    del x
    assert digest(a.case)==md['flow_case_sha256']==src['flow_case_sha256']
    assert digest(a.matrix)==src['output_sha256']
    assert digest(a.basis)==src['basis'] and digest(a.far/'parents.npz')==src['parents']
    data=a.case.with_name(a.case.name.replace('.cas.h5','.dat.h5'))
    assert digest(data)==src['flow_data_sha256']
    src.update(dual=digest(Path(__file__)),fp64=digest(a.reference))
    alpha,rl,rv=phase_values(data,A.shape[0])
    b,diag=net_flux(a.case,data,A.shape[0],rl,rv)
    b/=src['dt_s']
    assert hashlib.sha256(b.tobytes()).hexdigest()==orig['rhs_sha256']
    del rl,rv,alpha
    out=dict(inputs=src,diagnostics=diag,rhs_sha256=orig['rhs_sha256'],records=[])
    sol={}
    for k in a.order:
        gc.collect();guard()
        t=clock();cpu=time.process_time()
        M,desc=make(A,a.far,a.basis,k)
        obj=dict(method=k,setup_s=clock()-t,setup_cpu=time.process_time()-cpu,description=desc)
        t=clock();cpu=time.process_time()
        sol[k],check=project(A,b,M)
        obj.update(solve_s=clock()-t,solve_cpu=time.process_time()-cpu)
        obj.update(check);obj.update(peak_MB=peak(),elapsed_s=obj['setup_s']+obj['solve_s'])
        out['records'].append(obj)
        print(k,obj['elapsed_s'],check,peak(),flush=True)
        write(a.dest,out);del M
    h,l=sol['sym'];u,v=sol['direct'];gap=(h-u)+(l-v)
    out.update(delta_max_Pa=float(np.max(abs(gap))),delta_rel=float(np.linalg.norm(gap)/np.linalg.norm(h)),
               valid=all(o['success'] for o in out['records']))
    if out['valid']:
        t={o['method']:o['elapsed_s'] for o in out['records']}
        out['speed']=t['sym']/t['direct']
    write(a.dest,out)
    if not out['valid']:raise ArithmeticError('two-part true residual')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('matrix',type=Path);ap.add_argument('far',type=Path)
    ap.add_argument('dest',type=Path);ap.add_argument('case',type=Path)
    ap.add_argument('basis',type=Path);ap.add_argument('reference',type=Path)
    ap.add_argument('--order',nargs=2,choices=['sym','direct'],default=['sym','direct'])
    run(ap.parse_args())
