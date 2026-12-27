"""Face operators for v6."""
from compatible import *
from scipy.sparse.csgraph import connected_components
class Faces:
    def __init__(self,d):
        self.d=d
        u,v=self.u,self.v=d.pu,d.pv
        self.o=o=d.po
        fs=~d.solid[d.i]&~d.solid[d.j]
        self.n=d.normal[fs];self.no=d.bnormal[d.out];self.ol=d.blength[d.out]
        self.theta=d.D2/(d.D1+d.D2)
        assert np.min(((d.xy[d.v]-d.xy[d.u])*self.n).sum(axis=1))>0
        wall=d.solid[d.j]&~d.solid[d.i]
        bs=d.bzone==4
        self.wc=np.r_[d.idx[d.i[wall]],d.idx[d.bi[bs]]]
        assert self.wc.min()>=0
        self.wall_k=np.r_[d.length[wall]/d.di[wall],d.blength[bs]/d.bd[bs]]
        self.G=Graph(d.n,u,v)
        # Weighted least-squares reconstruction of a normal velocity increment,
        # with zero normal increments on impermeable copper and outer walls.
        h=np.r_[u,v,o,self.wc]
        weights=np.r_[d.LF,d.LF,self.ol,d.length[wall],d.blength[bs]]
        nn=np.vstack((self.n,self.n,self.no,d.normal[wall],d.bnormal[bs]))
        M=np.array([add(d.n,h,weights*nn[:,i]*nn[:,j]) for i,j in ((0,0),(0,1),(1,1))])
        det=M[0]*M[2]-M[1]**2
        assert det.min()>0
        self.inv=M/det
    def recover(self,q,out):
        # Both q and the normal reverse sign on cell j, hence positive scatter.
        b,c=[add(self.d.n,self.u,q*x)+add(self.d.n,self.v,q*x)+add(self.d.n,self.o,out*y)
             for x,y in zip(self.n.T,self.no.T)]
        a,h,d=self.inv
        return np.column_stack((d*b-h*c,a*c-h*b))
    def interp(self,du):
        t=self.theta
        di=np.sum(du[self.u]*self.n,axis=1)
        dj=np.sum(du[self.v]*self.n,axis=1)
        return self.d.LF*(di*t+(1-t)*dj),self.ol*np.sum(du[self.o]*self.no,axis=1)
    def transport(self,q,out,rho,U,face_alpha=None):
        # Positive face volume is i->j. Inlet backflow is saturated liquid at rest.
        u,v,o=self.u,self.v,self.o
        if face_alpha is None:m=q*rho[np.where(q>=0,u,v)]
        else:m=q*((1.-face_alpha)*L+face_alpha*V)
        F=m[:,None]*U[np.where(q>=0,u,v)]
        mo=out*np.where(out>=0,rho[o],L)
        Fo=np.maximum(mo,0)[:,None]*U[o]
        div=lambda y,z:diff(self.d.n,u,v,y)+add(self.d.n,o,z)
        return div(m,mo),np.column_stack([div(y,z) for y,z in zip(F.T,Fo.T)])
    def viscous(self,a,M,U,dt,adv,opt):
        mu=.001003*(1-a)+1.34e-5*a
        eg=self.d.LF/(self.d.D1/mu[self.u]+self.d.D2/mu[self.v])
        wall=add(len(a),self.wc,self.wall_k*mu[self.wc])
        B=self.G.update(M+dt*wall,dt*eg)
        rhs=-dt*adv-(B@U-M[:,None]*U)
        if opt==0:
            inc=factor(B).solve(rhs)
        else:
            inv=1/B.diagonal()
            pre=LinearOperator(B.shape,matvec=lambda x:inv*x,dtype=float)
            cols=[]
            for r in rhs.T:
                x,flag=cg(B,r,M=pre,rtol=1e-11,atol=0,maxiter=100)
                if flag: raise RuntimeError(('momentum cg',flag))
                cols.append(x)
            inc=np.column_stack(cols)
        err=np.linalg.norm(B@inc-rhs)/max(np.linalg.norm(rhs),1e-30)
        if err>2e-10:raise RuntimeError(('momentum residual',err))
        return inc,err,(B@(U+inc)-M[:,None]*(U+inc))/dt

def joined(d,a,w):
    # Vapour reachability from the two pits on the accepted side of threshold 0.5.
    both=(a[d.u]>.5)&(a[d.v]>.5)
    adj=sparse.coo_matrix((np.ones(int(both.sum())),(d.pu[both],d.pv[both])),shape=(d.n,d.n))
    _,labels=connected_components(adj,directed=False)
    pits=np.isin(d.zone[d.fl],[152,179])&(a[d.fl]>.5)
    return (a[w.cell]>.5)&np.isin(labels[d.idx[w.cell]],np.unique(labels[pits]))

