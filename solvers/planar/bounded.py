"""Finite-interval donor PLIC face split and volume-budget flux limiter. SI, 2D."""
import numpy as np

def swept(d0,d1,dn):
    """Area fraction of unit square with d0 + (d1-d0)*x + dn*y < 0.
    This is the CDF of a sum of two uniforms. No sampling or clipping alpha fields.
    """
    a=np.abs(d1-d0);b=np.abs(dn)
    lo=np.minimum(a,b);hi=np.maximum(a,b)
    z=-np.minimum(d0,d1)-np.minimum(dn,0.)
    f=np.zeros_like(z)
    full=z>=hi+lo
    f[full]=1.
    mid=(z>0.)&~full
    left=mid&(z<lo)
    right=mid&(z>hi)
    flat=mid&~left&~right
    f[left]=z[left]**2/(2*lo[left]*hi[left])
    f[right]=1.-(hi[right]-z[right]+lo[right])**2/(2*lo[right]*hi[right])
    f[flat]=(z[flat]-.5*lo[flat])/hi[flat]
    return np.clip(f,0.,1.)

class Bounded:
    def __init__(self,d):
        self.d=d
        fs=~d.solid[d.i]&~d.solid[d.j]
        self.faces=d.edge_nodes[fs]
        self.n=d.normal[fs]
        self.rev=np.full(d.N,-1,np.int32)

    def apply(self,q,donor,dt,a,alo,front,geometry,eps):
        d=self.d
        # Always reconstruct true cellwise PLIC cuts for advection.
        if front.level_mode:
            front=geometry.update(a,eps=eps,guard=False)
        if front.vof_err>1e-9:raise ArithmeticError('donor volumes')
        self.rev.fill(-1);self.rev[front.host]=np.arange(len(front.host))
        rid=self.rev[donor];idx=np.flatnonzero(rid>=0)
        j=rid[idx];s=front.mid[j];n=front.normal[j]
        e=self.faces[idx]
        da=np.sum((d.nodes[e[:,0]]-s)*n,axis=1)
        db=np.sum((d.nodes[e[:,1]]-s)*n,axis=1)
        travel=-np.sum(self.n[idx]*n,axis=1)*q[idx]*dt/d.LF[idx]
        high=swept(da,db,travel)
        delta=high-a[donor[idx]]
        flux=q[idx]*dt*delta
        i0=d.u[idx];i1=d.v[idx]
        lose=np.where(flux>=0,i0,i1)
        gain=np.where(flux>=0,i1,i0)
        amp=np.abs(flux)
        # Corrections must lie inside donor and recipient low-order volume budgets.
        pos=np.bincount(gain,weights=amp,minlength=d.N)
        neg=np.bincount(lose,weights=amp,minlength=d.N)
        beta=np.minimum(1.,np.minimum(
            np.maximum(0.,alo[lose])*d.area[lose]/np.maximum(neg[lose],1e-100),
            np.maximum(0.,1.-alo[gain])*d.area[gain]/np.maximum(pos[gain],1e-100)))
        af=a[donor].copy()
        af[idx]+=beta*delta
        if np.min(af)<-1e-13 or np.max(af)>1.+1e-13:raise ArithmeticError('unbounded face fraction')
        corr=beta*amp
        va=np.bincount(gain,weights=corr,minlength=d.N)-np.bincount(lose,weights=corr,minlength=d.N)
        an=alo+va/d.area
        defect=abs(va.sum())/max(1e-99,corr.sum())
        if defect>1e-12:raise ArithmeticError('FCT conservation failure')
        return an,af,dict(corrected=len(j),limited=int(np.sum((beta<1.)&(amp>0.))),
                moved_m2=corr.sum(),accepted_ratio=corr.sum()/max(1e-99,amp.sum()),antisymmetry=defect)
