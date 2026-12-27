"""Sparse donor PLIC/FCT work on the original face ordering.

The caller still owns the separate VOF consistency check against q*af.
Use one instance per concurrent solve, as with bounded.Bounded.
"""
from bounded import Bounded
import numpy as np
from numba import njit


@njit(cache=True,nogil=True)
def _gather(a,donor,rev,idx):
    af=np.empty(len(donor))
    size=0
    for k in range(len(donor)):
        c=donor[k]
        af[k]=a[c]
        if rev[c]>=0:
            idx[size]=k
            size+=1
    return af,size


@njit(cache=True,nogil=True)
def _sparse(q,donor,dt,alo,mid,normal,edges,fn,nodes,lf,u,v,area,
            af,idx,rev,scratch):
    m=len(idx)
    lose=np.empty(m,np.int32);gain=np.empty(m,np.int32)
    amp=np.empty(m);delta=np.empty(m);corr=np.empty(m)
    # Only selected faces contribute to the two independent correction budgets.
    # Clear all participating rows first so that reuse is safe after a rejected step.
    for r in range(m):
        k=idx[r]
        for s in range(4):
            scratch[u[k],s]=0.
            scratch[v[k],s]=0.
    for r in range(m):
        k=idx[r];j=rev[donor[k]]
        x=normal[j,0];y=normal[j,1]
        mx=mid[j,0];my=mid[j,1]
        t=edges[k,0];w=edges[k,1]
        da=(nodes[t,0]-mx)*x+(nodes[t,1]-my)*y
        db=(nodes[w,0]-mx)*x+(nodes[w,1]-my)*y
        dn=-(fn[k,0]*x+fn[k,1]*y)*q[k]*dt/lf[k]
        a=abs(db-da);b=abs(dn)
        lo=min(a,b);hi=max(a,b)
        z=-min(da,db)-min(dn,0.)
        if z>=hi+lo: high=1.
        elif z<=0.: high=0.
        elif z<lo: high=z*z/(2.*lo*hi)
        elif z>hi:
            c=hi-z+lo
            high=1.-c*c/(2.*lo*hi)
        else:high=(z-.5*lo)/hi
        delta[r]=min(1.,max(0.,high))-af[k]
        f=q[k]*dt*delta[r]
        i=u[k] if f>=0 else v[k]
        j=v[k] if f>=0 else u[k]
        lose[r]=i;gain[r]=j;vol=abs(f);amp[r]=vol
        scratch[i,0]+=vol
        scratch[j,1]+=vol
    limited=0
    for r in range(m):
        i=lose[r];j=gain[r];k=idx[r]
        bi=max(0.,alo[i])*area[i]/max(scratch[i,0],1e-100)
        bj=max(0.,1.-alo[j])*area[j]/max(scratch[j,1],1e-100)
        beta=min(1.,min(bi,bj))
        if beta<1. and amp[r]>0.:limited+=1
        af[k]+=beta*delta[r]
        c=beta*amp[r];corr[r]=c
        scratch[i,2]+=c
        scratch[j,3]+=c
    # Keep full-domain va for the exact same NumPy reduction (including zero rows).
    va=np.zeros(len(alo));an=alo.copy()
    for r in range(m):
        i=lose[r];j=gain[r]
        va[i]=scratch[i,3]-scratch[i,2]
        va[j]=scratch[j,3]-scratch[j,2]
        an[i]=alo[i]+va[i]/area[i]
        an[j]=alo[j]+va[j]/area[j]
    return an,va,corr,amp,limited


class RapidBounded(Bounded):
    def __init__(self,d):
        super().__init__(d)
        self._indices=np.empty(len(d.u),np.int32)
        self._scratch=np.empty((d.N,4))

    def apply(self,q,donor,dt,a,alo,front,geometry,eps):
        d=self.d
        if front.level_mode:
            front=geometry.update(a,eps=eps,guard=False)
        if front.vof_err>1.e-9:raise ArithmeticError('donor volumes')
        self.rev[front.host]=np.arange(len(front.host),dtype=np.int32)
        try:
            af,m=_gather(a,donor,self.rev,self._indices)
            an,va,corr,amp,limited=_sparse(q,donor,dt,alo,front.mid,front.normal,
                 self.faces,self.n,d.nodes,d.LF,d.u,d.v,d.area,af,self._indices[:m],
                 self.rev,self._scratch)
        finally:
            self.rev[front.host]=-1
        if np.min(af)<-1.e-13 or np.max(af)>1.+1.e-13:
            raise ArithmeticError('unbounded face fraction')
        moved=corr.sum()
        defect=abs(va.sum())/max(1.e-99,moved)
        if defect>1.e-12:raise ArithmeticError('FCT conservation failure')
        return an,af,dict(corrected=m,limited=limited,moved_m2=moved,
            accepted_ratio=moved/max(1.e-99,amp.sum()),antisymmetry=defect)
