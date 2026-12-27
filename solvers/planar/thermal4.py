"""Heat-only checked IC(0)-PCG, preserving the current Graph operator and RHS."""
from graph import Solver, LinearOperator, now, cg, np, njit

@njit(cache=True,nogil=True)
def _ichol(rp,ci,v):
    # Lower triangular square root of a zero-fill approximation, sorted CSR.
    n=len(rp)-1
    d=np.empty(n);cap=np.empty(n);g=np.empty_like(v)
    for i in range(n):
        s=0.;p=-1
        for k in range(rp[i],rp[i+1]):
            j=ci[k]
            s+=v[k]
            if i==j:p=k
            elif v[k]>0.:return False,d,cap,g
        if p<0 or not (s>0.):return False,d,cap,g
        cap[i]=s
        diag=v[p]
        for k in range(rp[i],p):
            j=ci[k]
            a=rp[i];b=rp[j];t=v[k]
            while a<k and ci[b]<j:
                if ci[a]==ci[b]:
                    t-=g[a]*g[b];a+=1;b+=1
                elif ci[a]<ci[b]:a+=1
                else:b+=1
            t*=d[j]
            g[k]=t;diag-=t*t
        if not (diag>0.):return False,d,cap,g
        d[i]=1/np.sqrt(diag)
    return True,d,cap,g

@njit(cache=True,nogil=True)
def _solve(rp,ci,g,d,r):
    z=np.empty_like(r)
    for i in range(len(r)):
        t=r[i]
        for p in range(rp[i],rp[i+1]):
            j=ci[p]
            if j>=i:break
            t-=g[p]*z[j]
        z[i]=t*d[i]
    for i in range(len(r)-1,-1,-1):
        t=z[i]*d[i];z[i]=t
        for p in range(rp[i],rp[i+1]):
            j=ci[p]
            if j>=i:break
            z[j]-=g[p]*t
    return z

class HeatSolver(Solver):
    """Graph heat matrices are symmetric M-matrices. max|r_i|/(A 1)_i
    bounds the maximum temperature error by the discrete maximum principle."""
    temperature_limit=1.e-6
    def solve(self,A,b):
        if self.kind!='heat' or not self.mode or A.format!='csr' or not A.has_canonical_format:
            return super().solve(A,b)
        start=now();rp=A.indptr;ci=A.indices
        ok,d,cap,g=_ichol(rp,ci,A.data)
        steps=[0]
        def it(x):steps[0]+=1
        if ok:
            pre=LinearOperator(A.shape,matvec=lambda r:_solve(rp,ci,g,d,r),dtype=float)
            norm=max(np.linalg.norm(b),1.e-30)
            x=self.x if self.x is not None and self.x.shape==b.shape else b/cap
            # Solve for the correction; a small norm alone misses low-capacity cells.
            for _ in range(2):
                rhs=b-A@x
                dx,flag=cg(A,rhs,M=pre,rtol=0.,atol=min(norm*self.rtol*.35,
                           .4*np.linalg.norm(rhs)),callback=it,maxiter=32)
                x=x+dx
                r=A@x-b
                residual=np.linalg.norm(r)/norm
                bound=np.max(np.abs(r)/cap)
                if residual<self.rtol and bound<=self.temperature_limit and np.all(np.isfinite(x)):
                    self.log.append(dict(kind=self.kind,seconds=now()-start,reused=0,
                        iterations=steps[0],residual=residual,thermal_bound_K=bound,
                        thermal_method='ic0',thermal_fallback=0))
                    self.x=x
                    return x
                if flag:break
        # Force the original graph.Solver direct path on failure. Never return
        # an old LU-preconditioned approximation without the capacity check.
        self.lu=None
        x=super().solve(A,b)
        bound=None
        if ok:
            bound=float(np.max(np.abs(A@x-b)/cap))
            if not bound<=self.temperature_limit:raise ValueError(('heat temperature bound',bound))
        self.log[-1].update(seconds=now()-start,thermal_method='original',thermal_fallback=1,
            thermal_bound_K=bound,iterations=steps[0])
        return x
