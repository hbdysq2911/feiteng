"""Reduced heat corrections. The original full matrix certifies every accepted result.
For the heat Graph the constant-field image A@1 is heat capacity. All off-diagonals
are nonpositive and A is strictly diagonally dominant. Hence max|r|/(A@1)
(componentwise division before maximum) bounds worst-case temperature error.
"""
from thermal4 import HeatSolver, _ichol, _solve
from graph import np, njit, cg, LinearOperator, sparse, now

@njit(cache=True,nogil=True)
def _capacity(rp,ci,a):
    n=len(rp)-1
    cap=np.empty(n);inv=np.empty(n)
    for i in range(n):
        diag=0.;c=0.
        for k in range(rp[i],rp[i+1]):
            c+=a[k]
            if ci[k]==i:diag=a[k]
            elif a[k]>0:return False,cap,inv
        if not (diag>0. and c>0.):return False,cap,inv
        cap[i]=c;inv[i]=1./diag
    return True,cap,inv

@njit(cache=True,nogil=True)
def _expand(rp,ci,data,active,layers):
    # Only traverse connections that currently conduct heat.
    n=len(active)
    front=np.empty(n,np.int32);end=0
    for i in range(n):
        if active[i]:
            front[end]=i;end+=1
    begin=0
    for _ in range(layers):
        old=end
        for k in range(begin,old):
            i=front[k]
            for h in range(rp[i],rp[i+1]):
                j=ci[h]
                if not active[j] and data[h]!=0.:
                    active[j]=True;front[end]=j;end+=1
        begin=old
        if old==end:break
    return end

@njit(cache=True,nogil=True)
def _principal(rp,ci,a,idx):
    # Preserve row order, all internal links and the full diagonal,
    # i.e. zero correction, not zero temperature, on the exterior.
    n=len(idx);lookup=np.full(len(rp)-1,-1,np.int32)
    nnz=0
    for k in range(n):
        i=idx[k];lookup[i]=k;nnz+=rp[i+1]-rp[i]
    row=np.empty(n+1,np.int32);col=np.empty(nnz,np.int32);v=np.empty(nnz)
    row[0]=0;end=0
    for k in range(n):
        i=idx[k]
        for j in range(rp[i],rp[i+1]):
            q=lookup[ci[j]]
            if q>=0:
                v[end]=a[j];col[end]=q;end+=1
        row[k+1]=end
    return row,col[:end],v[:end]

class LocalHeat(HeatSolver):
    """Same public interface as HeatSolver. No clipping or frozen rows at acceptance."""
    max_fraction=.66
    def solve(self,A,b):
        if self.kind!='heat' or not self.mode or A.format!='csr' or not A.has_canonical_format:
            return super().solve(A,b)
        t=now();rp=A.indptr;ci=A.indices;n=len(b)
        ok,cap,inv=_capacity(rp,ci,A.data)
        norm=max(np.linalg.norm(b),1.e-30)
        budget=norm*self.rtol
        steps=[0];sizes=[];seeds=[]
        def it(z):steps[0]+=1
        if ok:
            x=self.x.copy() if self.x is not None and self.x.shape==b.shape else b/cap
            # Suppress widespread small perturbations in capacity-dominated rows.
            # These cheap sweeps are a predictor only, never the acceptance test.
            for _ in range(3):x+=inv*(b-A@x)
            active=np.zeros(n,dtype=np.bool_)
            for attempt in range(3):
                r=b-A@x
                bound=np.max(abs(r)/cap)
                rel=np.linalg.norm(r)/norm
                if bound<self.temperature_limit and rel<self.rtol and np.isfinite(x).all():
                    self.log.append(dict(kind=self.kind,seconds=now()-t,reused=0,
                        iterations=steps[0],residual=rel,thermal_bound_K=bound,
                        thermal_method='local_ic0',thermal_fallback=0,
                        local_sizes=sizes,local_seeds=seeds,local_fallback=0))
                    self.x=x
                    return x
                if attempt==2:break
                active|=abs(r)>np.minimum(.2*budget/np.sqrt(n),.25*self.temperature_limit*cap)
                seeds.append(int(active.sum()))
                size=_expand(rp,ci,A.data,active,3 if not attempt else 5)
                sizes.append(size)
                if size>n*self.max_fraction or size==0:break
                idx=np.flatnonzero(active)
                pr,pc,pv=_principal(rp,ci,A.data,idx)
                good,d,_,g=_ichol(pr,pc,pv)
                if not good:break
                mat=sparse.csr_matrix((pv,pc,pr),shape=(size,size),copy=False)
                pre=LinearOperator(mat.shape,matvec=lambda u:_solve(pr,pc,g,d,u),dtype=float)
                rhs=r[idx]
                dx,flag=cg(mat,rhs,M=pre,rtol=0.,
                        atol=min(.18*budget,.001*np.linalg.norm(rhs)),maxiter=36,callback=it)
                if flag or not np.all(np.isfinite(dx)):break
                x[idx]+=dx
        # The original verified heat solver receives the full system and its
        # untouched previous solution if local corrections cannot be certified.
        x=super().solve(A,b)
        row=self.log[-1]
        if ok:
            r=A@x-b
            bound=np.max(abs(r)/cap);rel=np.linalg.norm(r)/norm
            if not (bound<self.temperature_limit and rel<self.rtol and np.isfinite(x).all()):
                raise ValueError(('uncertified heat fallback',bound,rel))
            row.update(residual=rel,thermal_bound_K=bound)
        row.update(seconds=now()-t,iterations=steps[0]+row['iterations'],local_sizes=sizes,
                   local_seeds=seeds,local_fallback=1)
        return x
