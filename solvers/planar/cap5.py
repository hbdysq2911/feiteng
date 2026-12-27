"""Balanced planar face force using signed local osculating circles fitted to PLIC midpoints.
n points out of vapour; m points from copper into fluid. cos(theta_liquid)=-n.m.
No axisymmetric curvature or cleanup. See cap_notes.md for assumptions and limits.
"""
import numpy as np
from scipy.spatial import cKDTree
SIGMA=0.05891
MU=0.001003

def _norm(x):
    return np.sqrt(np.sum(x*x,axis=-1))

def _dot(x,y):
    return np.sum(x*y,axis=-1)

def _perp(x):
    return np.column_stack((-x[:,1],x[:,0]))

class Capillary:
    def __init__(self,d,theta_deg=90.,dynamic=False,sigma=SIGMA,slip_length=1.e-8):
        self.d=d
        self.theta_deg=float(theta_deg)
        self.dynamic=bool(dynamic)
        self.slip_length=float(slip_length)
        self.sigma=float(sigma)
        if not 0.<self.theta_deg<180. or not np.isfinite(sigma) or sigma<=0 or not np.isfinite(slip_length) or slip_length<=0:
            raise ValueError('invalid contact angle, tension or slip scale')
        self.h=np.sqrt(d.area)
        faces=(d.zone[d.i]!=125)&(d.zone[d.j]!=125)
        self.mid=d.mid[faces]
        if not np.array_equal(d.i[faces],d.u) or not np.array_equal(d.j[faces],d.v):
            raise ValueError('face order mismatch')
        self.w=np.flatnonzero(np.isin(d.face_zone,[62,2,6]))
        self.owner=d.i[self.w]
        if not np.all((d.zone[self.owner]!=125)&(d.zone[d.j[self.w]]==125)):
            raise ValueError('wall orientation must be fluid -> copper')
        self.m=-d.normal[self.w]
        self.wmid=d.mid[self.w]
        self.wtree=cKDTree(self.wmid)
        self.wlocal=d.idx[self.owner]
        self.wlength=d.length[self.w]
        self.wh=self.h[self.owner]
        self.hface=np.maximum(self.h[d.u],self.h[d.v])
        # Exact compact support. A jump far outside every segment's 3*hface
        # stencil contributes precisely zero, even when its VOF jump is nonzero.
        # With bins wider than this radius, covering each PLIC bin plus the
        # eight neighbouring bins keeps every potentially contributing face.
        self.side=3.10*self.hface.max()
        self.xy0=np.min(d.nodes,axis=0)
        shape=np.floor((np.max(d.nodes,axis=0)-self.xy0)/self.side).astype(np.int64)+5
        self.nbin=int(shape[0]*shape[1])
        self.stride=int(shape[1])
        self.halo=(np.arange(-1,2)*self.stride)[:,None]+np.arange(-1,2)
        self.ibin=self._bins(self.mid)

    def _bins(self,xy):
        ix=np.floor((xy-self.xy0)/self.side).astype(np.int64)+2
        return ix[:,0]*self.stride+ix[:,1]

    def _contact(self,f,U):
        d=self.d
        # A planar PLIC segment must reach a physical wall edge. Never mirror
        # across a pit opening or apply the tangent of a different edge at a corner.
        order=np.argsort(f.host)
        ref=np.searchsorted(f.host[order],self.owner)
        sel=np.flatnonzero((ref<len(order))&(f.host[order[np.minimum(ref,len(order)-1)]]==self.owner))
        i=order[ref[sel]]
        tangent=_perp(f.normal[i])
        m=self.m[sel]
        den=_dot(tangent,m)
        path=_dot(self.wmid[sel]-f.mid[i],m)/np.where(abs(den)>1e-9,den,1.)
        pt=f.mid[i]+path[:,None]*tangent
        tol=1e-7*self.wh[sel]
        ok=(abs(den)>1e-9)&(abs(path)<=.5*f.dl[i]+tol)&(_norm(pt-self.wmid[sel])<=.5*self.wlength[sel]+tol)
        i=i[ok];sel=sel[ok];pt=pt[ok];m=m[ok]
        # At a corner, a single cut cannot satisfy two different wall normals.
        # Retain only the edge crossed most transversely per PLIC segment.
        if len(i)>1:
            ord0=np.argsort(-abs(den[ok]))
            keep=ord0[np.unique(i[ord0],return_index=True)[1]]
            i=i[keep];sel=sel[keep];pt=pt[keep];m=m[keep]
        et=_perp(m)
        et*=np.where(_dot(et,f.normal[i])>=0.,1.,-1.)[:,None]
        theta=np.full(len(sel),np.deg2rad(self.theta_deg))
        if self.dynamic and len(sel):
            uadv=-_dot(U[self.wlocal[sel]],et)
            log=np.log(np.maximum(self.wh[sel]/self.slip_length,1.))
            theta=np.clip(np.cbrt(theta**3+9.*log*MU*uadv/self.sigma),np.deg2rad(5.),np.deg2rad(175.))
        nc=np.sin(theta[:,None])*et-np.cos(theta[:,None])*m
        return pt,nc,theta,i

    def _fit(self,f,contact):
        pt,nc,theta,i=contact
        n=f.normal;t=_perp(n);h=self.h[f.host]
        pts=f.mid
        tree=cKDTree(pts)
        # Weighted local, orientation-compatible neighbourhood. Endpoints of the
        # support taper to zero, so swapping the last neighbour is continuous.
        dist,idx=tree.query(pts,k=list(range(1,min(len(n),17)+1)))
        scale=np.maximum(4.*h,np.minimum(13.*h,dist[:,-1]*1.10))
        c=_dot(n[:,None,:],n[idx])
        r=dist/scale[:,None]
        weight=(np.maximum(1.-r*r,0.)**3*np.clip((c-.30)/.50,0.,1.)**2*
                np.minimum(f.dl[idx]/h[:,None],2.))
        if len(i):
            wc,which=cKDTree(pt).query(pts)
            wall_t=_perp(nc[which])
            # Only the same surface sheet can receive this contact condition.
            influence=(np.maximum(0.,1.-(wc/(4.*h[i[which]]))**2)**2
                     *np.clip((_dot(n,n[i[which]])-.4)/.4,0.,1.))
        k=np.zeros(len(n))
        for sweep in (0,1):
            # The mean normal sag of a circular arc relative to its centreline
            # tangent is -k*dl^2/24, to leading order in k*dl.
            p=pts+(k*f.dl*f.dl/24.)[:,None]*n
            delta=(p[idx]-p[:,None,:])/scale[:,None,None]
            x=_dot(delta,t[:,None,:]);y=_dot(delta,n[:,None,:])
            D=np.stack([np.ones_like(x),x,x*x+y*y],axis=2)
            Dt=np.swapaxes(D*weight[:,:,None],1,2)
            A=Dt@D
            b=(Dt@y[:,:,None])[:,:,0]
            good=(np.linalg.det(A)>1e-12)&((weight>1e-5).sum(1)>=3)
            A[~good]=np.eye(3);b[~good]=0.
            inv=np.linalg.inv(A)
            z=(inv@b[:,:,None])[:,:,0]
            if len(i):
                # Impose derivative along the desired contact tangent at the
                # actual intersection, by a constrained least-squares projection.
                pc=(pt[which]-p)/scale[:,None]
                row=np.column_stack((np.zeros(len(n)),_dot(t,wall_t),2.*_dot(pc,wall_t)))
                v=(inv@row[:,:,None])[:,:,0]
                e=_dot(z,row)-_dot(n,wall_t)
                z-=(influence*good*e/np.maximum(_dot(row,v),1e-20))[:,None]*v
            off,slope,quad=z.T
            det=1.+slope*slope-4.*off*quad
            good&=det>1.e-10
            raw=-2.*quad/(scale*np.sqrt(np.maximum(det,1.e-10)))
            k=np.where(good,np.clip(raw*h,-1.,1.)/h,0.)
        return tree,k,good,int(np.sum(good&(np.abs(raw*h)>1.)))

    @staticmethod
    def _extend(tree,k,good,points,h):
        dist,idx=tree.query(points,k=list(range(1,min(len(k),7)+1)))
        r=dist/h[:,None]
        weight=good[idx]*np.maximum(1.-(r/3.)**2,0.)**3/(.40+r*r)
        total=weight.sum(1)
        return (weight*k[idx]).sum(1)/np.maximum(total,1e-100),total>0

    def compute(self,a,front,U,dt):
        """Return jump, matching radii for walls 2/6/62, scalar diagnostics.
        Apply as q_trial -= dt * w * jump before pressure projection.
        """
        if not np.isfinite(dt) or dt<=0:raise ValueError('invalid time step')
        d=self.d
        jump=a[d.u]-a[d.v]
        active=np.flatnonzero(jump)
        rm=np.zeros(len(self.w))
        stat=dict(cap_segments=len(front.host),cap_contacts=0,cap_unfit=0,cap_limited=0,cap_uncovered=0,
                  cap_theta_min_deg=self.theta_deg,cap_theta_max_deg=self.theta_deg,cap_kmax=0.,cap_jump_max_Pa=0.,
                  cap_uncovered_jump=0.,cap_dynamic=int(self.dynamic))
        if len(front.host)==0:
            stat.update(cap_uncovered=len(active),cap_uncovered_jump=np.max(abs(jump),initial=0.))
            jump.fill(0.)
            self.kappa=np.empty(0)
            return jump,rm,stat
        ct=self._contact(front,U)
        if len(ct[0]):
            stat.update(cap_contacts=len(ct[0]),cap_theta_min_deg=float(np.rad2deg(min(ct[2]))),
                        cap_theta_max_deg=float(np.rad2deg(max(ct[2]))))
        tree,k,good,limited=self._fit(front,ct)
        self.kappa=k
        coarse=np.zeros(self.nbin,bool)
        coarse[self._bins(front.mid)[:,None]+self.halo.ravel()]=True
        keep=coarse[self.ibin[active]]
        local=active[keep]
        kf,valid=self._extend(tree,k,good,self.mid[local],self.hface[local])
        # Do not assign a fictitious radius to a remote, flat or unresolved face.
        cand=np.unique(np.concatenate(tree.query_ball_tree(self.wtree,r=3.*self.wh.max()))) if len(k) else np.empty(0)
        cand=cand.astype(int)
        if len(cand):
            kw,ok=self._extend(tree,k,good,self.wmid[cand],self.wh[cand])
            ok&=abs(kw)>1.e-8
            rm[cand[ok]]=1./abs(kw[ok])
        keep[keep]=valid
        missed=active[~keep]
        stat.update(cap_unfit=int((~good).sum()),cap_limited=limited,cap_uncovered=len(missed),
                    cap_uncovered_jump=float(np.max(abs(jump[missed]),initial=0.)),cap_kmax=float(np.max(abs(k))))
        jump[missed]*=0.
        jump[local]*=self.sigma*kf
        stat['cap_jump_max_Pa']=float(np.max(abs(jump[local]),initial=0.))
        if not np.isfinite(jump).all() or not np.isfinite(rm).all():raise ArithmeticError('nonfinite capillary field')
        return jump,rm,stat

