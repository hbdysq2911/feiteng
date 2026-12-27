"""PLIC geometry only. No thermal stencil or smoothing."""
from pathlib import Path
import os,math
from types import SimpleNamespace
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from numba import njit
BASE=Path(__file__).resolve().parent
MESH=BASE/"planar.npz"
KL,KV,H,K=.6,.0261,2256400.,.12196238460574935

@njit
def _cut(vertices,count,origin,scale,x,y,h):
    """Return normalized clipped area plus two intersection points in local cell coordinates."""
    ax=(vertices[count-1,0]-origin[0])/scale;ay=(vertices[count-1,1]-origin[1])/scale
    fa=x*ax+y*ay-h
    A=0.;sx=0.;sy=0.;tx=0.;ty=0.
    for k in range(count):
        bx=(vertices[k,0]-origin[0])/scale;by=(vertices[k,1]-origin[1])/scale
        fb=x*bx+y*by-h
        if (fa<0.)!=(fb<0.):
            r=fa/(fa-fb)
            qx=ax+r*(bx-ax);qy=ay+r*(by-ay)
            if fa<0.:
                sx=qx;sy=qy;A+=ax*qy-ay*qx
            else:
                tx=qx;ty=qy;A+=qx*by-qy*bx
        elif fa<0.:
            A+=ax*by-ay*bx
        ax,ay,fa=bx,by,fb
    return .5*(A+sx*ty-sy*tx),sx,sy,tx,ty

@njit
def _offset(poly,num,o,h,x,y,alpha):
    lo=1.e30;hi=-1.e30
    for k in range(num):
        d=(x*(poly[k,0]-o[0])+y*(poly[k,1]-o[1]))/h
        lo=min(lo,d);hi=max(hi,d)
    a=(lo+hi)*.5
    for _ in range(44):
        A,s,t,u,v=_cut(poly,num,o,h,x,y,a)
        err=A-alpha
        if abs(err)<1.e-12:break
        if err>0:hi=a
        else:lo=a
        d=math.hypot(s-u,t-v)
        tmp=a-err/max(d,1.e-30)
        a=tmp if lo<tmp<hi else (lo+hi)*.5
    return a
@njit
def _obj(c,poly,nv,xy,area,alpha,near,angle):
    x=math.cos(angle);y=math.sin(angle);o=xy[c];h=math.sqrt(area[c])
    a=_offset(poly[c],nv[c],o,h,x,y,alpha[c])
    _,s,t,u,v=_cut(poly[c],nv[c],o,h,x,y,a)
    proj=.5*(-y*(s+u)+x*(t+v))
    f=0.;g=0.;gg=0.;sw=0.
    for k in near:
        rx=(xy[k,0]-o[0])/h;ry=(xy[k,1]-o[1])/h
        w=1./(1.+rx*rx+ry*ry)
        A,s,t,u,v=_cut(poly[k],nv[k],o,h,x,y,a)
        inv=area[c]/area[k]
        r=A*inv-alpha[k]
        deriv=(proj-.5*(-y*(s+u)+x*(t+v)))*math.hypot(s-u,t-v)*inv
        f+=w*r*r;g+=w*r*deriv;gg+=w*deriv*deriv;sw+=w
    return f/sw,g,gg
@njit
def _rebuild(host,xy,area,poly,nv,alpha,neighbors,local):
    result=np.zeros((len(host),10))
    for i,c in enumerate(host):
        h=math.sqrt(area[c]);o=xy[c];near=neighbors[c]
        xx=0.;yy=0.;xy0=0.;sx=0.;sy=0.
        for k in near:
            x=(xy[k,0]-o[0])/h;y=(xy[k,1]-o[1])/h
            w=1/(1+x*x+y*y)
            xx+=w*x*x;yy+=w*y*y;xy0+=w*x*y
            sx+=w*x*(alpha[c]-alpha[k]);sy+=w*y*(alpha[c]-alpha[k])
        det=xx*yy-xy0*xy0
        gx=(yy*sx-xy0*sy)/det;gy=(xx*sy-xy0*sx)/det
        mag=math.hypot(gx,gy)
        phi=math.atan2(gy,gx)
        if local:
            for _ in range(6):
                f,g,gg=_obj(c,poly,nv,xy,area,alpha,near,phi)
                if gg<1e-14:break
                delta=max(-.35,min(.35,g/gg))
                phi-=delta
                if abs(delta)<1e-6:break
        else:
            lo=phi-math.pi*.5;hi=phi+math.pi*.5
            k1=.3819660112501051
            a=lo+k1*(hi-lo);b=hi-k1*(hi-lo)
            fa=_obj(c,poly,nv,xy,area,alpha,near,a)[0]
            fb=_obj(c,poly,nv,xy,area,alpha,near,b)[0]
            for _ in range(38):
                if fa<fb:
                    hi,b,fb=b,a,fa
                    a=lo+k1*(hi-lo)
                    fa=_obj(c,poly,nv,xy,area,alpha,near,a)[0]
                else:
                    lo,a,fa=a,b,fb
                    b=hi-k1*(hi-lo)
                    fb=_obj(c,poly,nv,xy,area,alpha,near,b)[0]
            phi=.5*(lo+hi)
        x=math.cos(phi);y=math.sin(phi)
        f=_obj(c,poly,nv,xy,area,alpha,near,phi)[0]
        a=_offset(poly[c],nv[c],o,h,x,y,alpha[c])
        A,s,t,u,v=_cut(poly[c],nv[c],o,h,x,y,a)
        result[i,0]=o[0]+h*.5*(s+u);result[i,1]=o[1]+h*.5*(t+v)
        result[i,2]=x;result[i,3]=y;result[i,4]=h*math.hypot(s-u,t-v)
        result[i,5]=math.sqrt(f);result[i,6]=abs(A-alpha[c])
        result[i,7]=mag;result[i,8]=gx;result[i,9]=gy
    return result

class DynamicPLIC:
    def __init__(self,meshpath=MESH):
        with np.load(meshpath) as d:
            self.xy=d["xy"];self.area=d["area"];self.zone=d["zone"]
            n=len(self.area);i=d["i"];j=d["j"]
            self.main=np.flatnonzero(self.zone!=125)
            self.neighbors=np.zeros((n,13),np.int32)
            tree=cKDTree(self.xy[self.main])
            self.neighbors[self.main]=self.main[tree.query(self.xy[self.main],k=14,workers=1)[1][:,1:]]
            verts=d["nodes"]
            cells=np.repeat(np.r_[i,j,d["bi"]],2)
            faces=np.concatenate([d["edge_nodes"],d["edge_nodes"],d["bedge_nodes"]]).ravel()
            m=csr_matrix((np.ones(len(cells),np.int8),(cells,faces)),shape=(n,len(verts)))
            self.nv=nv=np.diff(m.indptr)
            pts=verts[m.indices];row=np.repeat(np.arange(n),nv)
            a=pts-self.xy[row]
            order=np.lexsort((np.arctan2(a[:,1],a[:,0]),row))
            self.poly=np.zeros((n,int(nv.max()),2))
            self.poly[row,np.arange(len(row))-m.indptr[row]]=pts[order]
    def update(self,alpha,eps=1e-5,method='local',guard=True):
        if method not in ('local','full'):raise ValueError('method=local or full')
        if not (0.<eps<.5):raise ValueError('eps must be in (0,.5)')
        a=np.asarray(alpha,dtype=np.float64)
        if a.shape!=self.area.shape or not np.isfinite(a).all() or a.min()<-1.e-10 or a.max()>1+1.e-10:raise ValueError('invalid alpha')
        h=self.main[(a[self.main]>eps)&(a[self.main]<1.-eps)]
        data=_rebuild(h,self.xy,self.area,self.poly,self.nv,a,self.neighbors,method=='local')
        raw=float(data[:,4].sum())
        diffuse=bool(len(h) and (np.median(data[:,5])>.035 or np.mean(data[:,5]>.08)>.1))
        if guard and diffuse: raise ArithmeticError('Diffuse interface needs remeshing')
        ok=data[:,4]>1.e-16
        h=h[ok]; t=data[ok]
        return SimpleNamespace(host=h,mid=t[:,:2],normal=t[:,2:4],mx=t[:,0],dl=t[:,4],
            raw_length=raw,excluded=int((~ok).sum()),diffuse=diffuse,level_mode=False,
            vof_err=float(np.max(t[:,6],initial=0.)),fit_rms=t[:,5])
    @staticmethod
    def rates(front,alpha,T):
        # T is the HOST cell temperature relative to Ts. Per unit depth.
        return K*T[front.host]*front.dl,0
