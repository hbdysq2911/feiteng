"""Variable-coefficient finite-volume systems. Old factors are preconditioners only."""
import os
for key in ('MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
from time import perf_counter as now
from pathlib import Path
import csv,math,json,hashlib,tempfile
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu,LinearOperator,cg
from numba import njit
ROOT=Path(__file__).resolve().parent
@njit(cache=True)
def make(a,diag,u,v,edges,iw,jw,ctr):
    for k in range(len(diag)):a[ctr[k]]=diag[k]
    for k in range(len(u)):
        w=edges[k]
        a[iw[k]]=-w;a[jw[k]]=-w
        a[ctr[u[k]]]+=w;a[ctr[v[k]]]+=w
class Graph:
    def __init__(self,n,u,v):
        z=np.arange(n,dtype=np.int32);self.n=n
        r=np.r_[z,u,v];c=np.r_[z,v,u]
        order=np.lexsort((c,r))
        inv=np.empty(len(order),np.int32);inv[order]=np.arange(len(order))
        assert not np.any((np.diff(r[order])==0)&(np.diff(c[order])==0))
        self.args=(inv[n:n+len(u)],inv[n+len(u):],inv[:n])
        self.A=sparse.csr_matrix((np.zeros(len(r)),c[order],np.r_[0,np.bincount(r).cumsum()]),shape=(n,n))
        self.u=u;self.v=v
        self.update(np.ones(n),np.ones(len(u)))
    def update(self,diag,weight):
        make(self.A.data,diag,self.u,self.v,weight,*self.args)
        return self.A
def factor(A):
    return splu(A.tocsc(),permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.,options=dict(SymmetricMode=True))
class Solver:
    def __init__(self,kind,mode,rtol):
        self.mode=mode;self.kind=kind;self.rtol=rtol
        self.lu=None;self.x=None;self.log=[]
    def solve(self,A,b):
        start=now()
        rel=math.inf;steps=[0];reused=0
        norm=np.linalg.norm(b)
        def it(x):steps[0]+=1
        if self.lu is not None and self.mode:
            if self.mode==2:
                scale=np.sqrt(self.d0/A.diagonal())
                M=LinearOperator(A.shape,matvec=lambda y:scale*self.lu.solve(scale*y),dtype=float)
            else:
                M=LinearOperator(A.shape,matvec=self.lu.solve,dtype=float)
            x,flag=cg(A,b,x0=self.x,M=M,rtol=self.rtol*.5,atol=0.,maxiter=16,callback=it)
            rel=np.linalg.norm(A@x-b)/max(norm,1e-30)
            reused=int(flag==0 and rel<self.rtol and np.all(np.isfinite(x)))
        if not reused:
            if self.mode==2:self.d0=A.diagonal()
            self.lu=factor(A)
            x=self.lu.solve(b)
            rel=np.linalg.norm(A@x-b)/max(norm,1e-30)
            if not np.isfinite(rel) or rel>self.rtol:raise ValueError((self.kind,'residual',rel))
        self.x=x
        self.log.append(dict(kind=self.kind,seconds=now()-start,reused=reused,iterations=steps[0],residual=rel))
        return x
def writecsv(p,vals):
    with p.open('x',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for v in vals for k in v)))
        w.writeheader();w.writerows(vals)
def dump(p,d):
    with p.open('x',encoding='utf-8') as f:json.dump(d,f,indent=2,allow_nan=False,default=lambda z:z.item())
