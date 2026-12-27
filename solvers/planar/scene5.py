"""Planar VOF geometry, boundary state and full restart data, SI per metre depth."""
from pathlib import Path
import os, sys, copy, hashlib
BASE=Path(__file__).resolve().parent
for env in ('OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[env]='1'
from threadpoolctl import threadpool_limits
from dynamic_plic import DynamicPLIC
from fastmomentum import TurboFaces
threadpool_limits(1)
class Paired(TurboFaces):
    def __init__(self,d):
        super().__init__(d)
        self.accepted_af=None
    def transport(self,q,out,rho,U,face_alpha=None):
        if face_alpha is None:
            # First step has no previous geometric flux, so retain the original initializer.
            return super().transport(q,out,rho,U,self.accepted_af)
        self.accepted_af=face_alpha
        return super().transport(q,out,rho,U,face_alpha)
from compatible import L,V,TS,H,CL,CV,RI,KL,KV,KC,Graph,Mesh,add,diff,maxabs
from wall import Wall,DRY
from scipy.spatial import cKDTree
from types import SimpleNamespace as NS
from dataclasses import dataclass,asdict
import numpy as np, json
MESH=BASE/'planar.npz'
SEEDS=BASE/'seeds.npz'
HSTEP=7.8125e-9
@dataclass(frozen=True)
class Config:
    theta_deg:float=90.
    dynamic:bool=False
    sigma:float=.05891
    film:str='b24'
    source_co:float=0.8
    max_halvings:int=12
    def __post_init__(self):
        if self.film != 'b24' or not (0<self.theta_deg<180 and self.sigma==.05891 and 0<self.source_co<=1 and 0<=self.max_halvings<=20):
            raise ValueError('Invalid physical settings')

class Grid:
    weights=Mesh.weights
    cap=Mesh.cap
    def __init__(self,file):
        self.file=Path(file)
        with np.load(file,allow_pickle=False) as data:
            for k in data.files:setattr(self,k,data[k])
        self.N=len(self.area)
        self.solid=self.zone==125
        self.fl=np.flatnonzero(~self.solid)
        self.n=len(self.fl)
        self.idx=np.full(self.N,-1,np.int32)
        self.idx[self.fl]=np.arange(self.n)
        self.ff=~(self.solid[self.i]|self.solid[self.j])
        self.u,self.v=self.i[self.ff],self.j[self.ff]
        self.pu,self.pv=self.idx[self.u],self.idx[self.v]
        self.D1,self.D2,self.LF=self.di[self.ff],self.dj[self.ff],self.length[self.ff]
        self.ny=self.normal[self.ff,1]
        self.out=self.bzone==68
        self.oi=self.bi[self.out];self.po=self.idx[self.oi]
        self.OW=self.blength[self.out]/self.bd[self.out]
        self.P=Graph(self.n,self.pu,self.pv)
        self.E=Graph(self.N,self.i,self.j)
        hot=self.bzone==60
        self.heat=add(self.N,self.bi[hot],50000*self.blength[hot])
        self.h=np.sqrt(self.area)
        if not (set(np.unique(self.zone))=={125,152,179,206} and self.heat.sum()>0 and len(self.oi)>0):raise ValueError('Wrong geometry')
    def private(self):
        d=copy.copy(self)
        for k in ('P','E'):
            graph=copy.copy(getattr(self,k));graph.A=graph.A.copy();setattr(d,k,graph)
        return d

class Film(Wall):
    VERSION='P6_HOST_B24_RAW_1'
    def __init__(self,d):
        self.sha=hashlib.sha256(d.file.read_bytes()).hexdigest()
        j=self.ids=np.flatnonzero(np.isin(d.face_zone,[2,6,62]))
        self.fid=d.face_id[j]
        self.cell,self.solid=d.i[j],d.j[j]
        self.n=len(j)
        assert not d.solid[self.cell].any() and d.solid[self.solid].all()
        self.x,self.y=d.mid[j].T
        self.A,self.V=d.length[j],d.area[self.cell]
        self.df,self.ds=d.di[j],d.dj[j]
        self.h=np.maximum(self.V/self.A,np.sqrt(self.V))
        self.uniq=np.bincount(self.cell,minlength=d.N)[self.cell]==1
        # Same-cell corners are ineligible for new deposition. No double allocation.
        normal=d.normal[j]; xy=d.mid[j]; tree=cKDTree(xy)
        self.smooth=self.uniq.copy()
        for k,ne in enumerate(tree.query_ball_point(xy,4*self.V/self.A)):
            if np.any(normal[ne]@normal[k]<.98):self.smooth[k]=False
        near=tree.query(xy,k=7)[1][:,1:]
        offset=xy[near]-xy[:,None]
        dist=offset[:,:,0]*normal[:,None,1]-offset[:,:,1]*normal[:,None,0]
        ok=((normal[near]*normal[:,None]).sum(axis=2)>.98)&(np.linalg.norm(offset,axis=2)<4*self.A[:,None])
        dist=np.where(ok,dist,0.)
        self.nb=near
        self.stencil=dist/np.maximum(np.sum(dist*dist,axis=1)[:,None],1.e-30)
        self.ready=self.pending=False
    def clone(self):
        c=copy.copy(self)
        for k in self.keys:
            if hasattr(self,k):setattr(c,k,getattr(self,k).copy())
        return c
    def gradient(self,a):
        return np.abs(((a[self.nb]-a[:,None])*self.stencil).sum(1))
    def surface(self,a,T):
        k=(1-a[self.cell])*KL+a[self.cell]*KV
        rs=self.ds/KC
        rf=self.df/k
        tc=T[self.solid]
        plain=tc-(tc-T[self.cell])*rs/(rs+rf)
        film=tc*(self.delta/KL+RI)/(rs+self.delta/KL+RI)
        return TS+np.where((self.delta>DRY)&(tc>0.),film,plain)
    def fresh(self,a,T):
        self.seed(a[self.cell],TS+T[self.solid],0.)
        self.Tw=self.surface(a,T)
    def write(self):
        return {'wall_'+k:getattr(self,k) for k in self.keys}

@dataclass
class State:
    a:np.ndarray
    T:np.ndarray
    U:np.ndarray
    wall:Film
    q:object=None
    out:object=None
    af:object=None
    p:object=None
    def fork(self):
        # Field arrays are replaced, never modified by propagation. Wall histories are in-place.
        return State(self.a,self.T,self.U,self.wall.clone(),self.q,self.out,self.af,self.p)
    def save(self,file,cfg):
        f=self.wall
        if self.af is None or f.pending:raise ValueError('Only accepted states with full face history')
        with Path(file).open('xb') as stream:
            np.savez(stream,a=self.a,T=self.T,U=self.U,q=self.q,out=self.out,af=self.af,p=self.p,
                     age=f.age,step=f.step,mesh=f.sha,fid=f.fid,version=f.VERSION,
                     cfg=json.dumps(asdict(cfg),sort_keys=True),**f.write())

class Scene:
    def __init__(self,file=MESH,cfg=Config()):
        self.cfg=cfg
        self.d=Grid(file)
        self.geom=DynamicPLIC(self.d.file)
        self.template=Film(self.d)
    def initial(self):
        d=self.d
        if self.template.sha!=hashlib.sha256(MESH.read_bytes()).hexdigest():raise ValueError('Map initial fields to this mesh before use')
        with np.load(SEEDS) as ar:a=ar['alpha']
        T=np.where(d.solid,5.,(1-a)*4.2*np.exp(-np.maximum(0,d.xy[:,1]-.002)/.00035)+a*.1)
        f=self.template.clone()
        f.fresh(a,T)
        return State(a,T,np.zeros((d.n,2)),f)
    def restore(self,file):
        d=self.d
        with np.load(file,allow_pickle=False) as z:
            f=self.template.clone()
            if z['version'].item()!=f.VERSION or z['mesh'].item()!=f.sha or not np.array_equal(z['fid'],f.fid) or z['cfg'].item()!=json.dumps(asdict(self.cfg),sort_keys=True):
                raise ValueError('Incompatible mesh, history or physical options')
            for k in f.keys:
                arr=z['wall_'+k]
                if arr.shape!=(f.n,) or not np.isfinite(arr).all():raise ValueError(k)
                setattr(f,k,arr)
            f.ready=True; f.step=int(z['step']); f.age=float(z['age'])
            s=State(z['a'],z['T'],z['U'],f,z['q'],z['out'],z['af'],z['p'])
        for v,shape in [(s.a,(d.N,)),(s.T,(d.N,)),(s.U,(d.n,2)),(s.q,d.LF.shape),(s.out,d.OW.shape),(s.af,d.LF.shape),(s.p,(d.n,))]:
            if v.shape!=shape or not np.isfinite(v).all():raise ValueError('Invalid fields')
        if not np.array_equal(f.alpha,s.a[f.cell]) or maxabs(f.balance())>=1e-15 or np.min(f.delta)<0 or np.min(s.a)<0 or np.max(s.a)>1 or np.min(s.af)<-1e-13 or np.max(s.af)>1+1e-13:raise ValueError('State mismatch')
        return s

