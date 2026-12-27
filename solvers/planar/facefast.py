"""Fused face work. Keep the componentwise scatter order of resume.Faces."""
import resume
import numpy as np
from numba import njit

@njit(cache=True,nogil=True)
def _recover(u,v,o,n,no,inv,q,out,unique):
    N=inv.shape[1]
    left=np.zeros((N,2));right=np.zeros((N,2))
    for k in range(len(u)):
        i=u[k];j=v[k]
        x=q[k]*n[k,0];y=q[k]*n[k,1]
        left[i,0]+=x;left[i,1]+=y
        right[j,0]+=x;right[j,1]+=y
    for i in range(N):
        left[i,0]+=right[i,0];left[i,1]+=right[i,1]
    if unique:
        for k in range(len(o)):
            i=o[k]
            left[i,0]+=out[k]*no[k,0];left[i,1]+=out[k]*no[k,1]
    else:
        right.fill(0.)
        for k in range(len(o)):
            i=o[k]
            right[i,0]+=out[k]*no[k,0];right[i,1]+=out[k]*no[k,1]
        for i in range(N):
            left[i,0]+=right[i,0];left[i,1]+=right[i,1]
    for i in range(N):
        b=left[i,0];c=left[i,1]
        left[i,0]=inv[2,i]*b-inv[1,i]*c
        left[i,1]=inv[0,i]*c-inv[1,i]*b
    return left

@njit(cache=True,nogil=True)
def _interp(u,v,o,n,no,theta,lf,ol,du):
    q=np.empty(len(u));out=np.empty(len(o))
    for k in range(len(u)):
        i=u[k];j=v[k]
        x=n[k,0];y=n[k,1]
        a=du[i,0]*x+du[i,1]*y;b=du[j,0]*x+du[j,1]*y
        t=theta[k]
        q[k]=lf[k]*(a*t+(1.-t)*b)
    for k in range(len(o)):
        i=o[k]
        out[k]=ol[k]*(du[i,0]*no[k,0]+du[i,1]*no[k,1])
    return q,out

@njit(cache=True,nogil=True)
def _transport(u,v,o,q,out,rho,U,af,L,V,unique):
    N=len(rho)
    mm=np.zeros(N);dm=np.zeros(N)
    pp=np.zeros((N,2));dp=np.zeros((N,2))
    for k in range(len(u)):
        i=u[k];j=v[k]
        t=i if q[k]>=0. else j
        r=rho[t] if af is None else (1.-af[k])*L+af[k]*V
        m=q[k]*r
        x=m*U[t,0];y=m*U[t,1]
        mm[i]+=m;pp[i,0]+=x;pp[i,1]+=y
        dm[j]+=m;dp[j,0]+=x;dp[j,1]+=y
    for i in range(N):
        mm[i]-=dm[i];pp[i,0]-=dp[i,0];pp[i,1]-=dp[i,1]
    if not unique:
        dm.fill(0.);dp.fill(0.)
    for k in range(len(o)):
        i=o[k]
        m=out[k]*(rho[i] if out[k]>=0. else L)
        adv=max(0.,m)
        if unique:
            mm[i]+=m;pp[i,0]+=adv*U[i,0];pp[i,1]+=adv*U[i,1]
        else:
            dm[i]+=m;dp[i,0]+=adv*U[i,0];dp[i,1]+=adv*U[i,1]
    if not unique:
        for i in range(N):
            mm[i]+=dm[i];pp[i,0]+=dp[i,0];pp[i,1]+=dp[i,1]
    return mm,pp

class FastFaces(resume.Faces):
    def __init__(self,d):
        super().__init__(d)
        self.unique=len(np.unique(self.o))==len(self.o)

    def recover(self,q,out):
        return _recover(self.u,self.v,self.o,self.n,self.no,self.inv,q,out,self.unique)

    def interp(self,du):
        return _interp(self.u,self.v,self.o,self.n,self.no,self.theta,self.d.LF,self.ol,du)

    def transport(self,q,out,rho,U,face_alpha=None):
        return _transport(self.u,self.v,self.o,q,out,rho,U,face_alpha,resume.L,resume.V,self.unique)

def _test():
    from types import SimpleNamespace
    rng=np.random.default_rng(8929)
    N=43;nf=300
    for o in (np.arange(7), np.array([4,3,4,5,6,3,0]), np.empty(0,dtype=int)):
        x=object.__new__(FastFaces)
        x.o=o;x.unique=len(o)==len(np.unique(o))
        x.u=rng.integers(N,size=nf,dtype=np.int32);x.v=rng.integers(N,size=nf,dtype=np.int32)
        x.d=SimpleNamespace(n=N,LF=rng.random(nf))
        x.inv=rng.normal(size=(3,N))
        x.n=rng.normal(size=(nf,2));x.no=rng.normal(size=(len(o),2))
        x.ol=rng.random(len(o));x.theta=rng.random(nf)
        q=rng.normal(size=nf);q[0]=0.;out=rng.normal(size=len(o))
        U=rng.normal(size=(N,2));rho=rng.uniform(.4,999,size=N)
        for name,args in [('recover',(q,out)),('interp',(U,)),
                          ('transport',(q,out,rho,U,None)),('transport',(q,out,rho,U,rng.random(nf)))]:
            a=getattr(resume.Faces,name)(x,*args)
            b=getattr(x,name)(*args)
            if isinstance(a,tuple):
                for l,r in zip(a,b):np.testing.assert_array_equal(l,r)
            else:np.testing.assert_array_equal(a,b)
    assert FastFaces.viscous is resume.Faces.viscous
    print('Exact float64 equality on 12 synthetic face cases; viscous inherited unchanged.')
if __name__=='__main__':_test()
