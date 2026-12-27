"""Evolving, restartable finite-volume fine/coarse operator. SI, 2-D planar only."""
from scene5 import *
from graph import now,factor
from resume import joined
from localheat import LocalHeat
from fastflux import RapidBounded
import assembly as asm
from bounded import swept

def geometric_start(d,advector,q,dt,a,g):
    up=np.where(q>=0,d.u,d.v)
    af=a[up]
    ids=np.full(d.N,-1,dtype=np.int32);ids[g.host]=np.arange(len(g.host))
    ix=np.flatnonzero(ids[up]>=0);k=ids[up[ix]]
    pts=d.nodes[advector.faces[ix]]
    n=g.normal[k]
    nd=np.sum((pts-g.mid[k,None])*n[:,None],axis=2)
    dn=-np.sum(advector.n[ix]*n,axis=1)*q[ix]*dt/d.LF[ix]
    af[ix]=swept(nd[:,0],nd[:,1],dn)
    return af

def sources(d,f,front,raw,a,dt,mode):
    rates,power=f.plan(dt)
    fw=f.cell; mf=rates*f.V
    if not np.allclose(mf*H,power*f.A,atol=1.e-13,rtol=1.e-8):raise ArithmeticError("film power")
    # Avoid charging a film-covered interval twice. A sub-step dryout releases
    # the uncovered fraction. Spatial overlap is approximated at host scale.
    m=f.film_fraction>0
    overlap=np.zeros(d.N)
    np.maximum.at(overlap,fw[m],f.film_fraction[m])
    i=front.host
    used=raw*(1-overlap[i])
    if mode!='b24':raise ValueError('independent film only')
    ma=used
    vol=add(d.N,i,ma*(1/V-1/L))+add(d.N,fw,mf/V)
    mdot=add(d.n,d.idx[fw],mf)
    return ma,mf,vol,mdot,int(np.count_nonzero(overlap[i])),0

class RetryStep(ArithmeticError):pass

def commit(d,f,a,T,rm,mode):
    fw=f.cell
    possible=(f.alpha<.5)&(a[fw]>=.5)&(f.state==1)&(f.trial<=DRY)
    conn=joined(d,a,f) if possible.any() else np.zeros(f.n,dtype=bool)
    born,dry,rewet=f.commit(a[fw],TS+T[f.solid],f.gradient(a[fw]),rm,conn)
    lost=0.
    f.Tw=f.surface(a,T)
    if maxabs(f.balance())>=1.e-15:raise ArithmeticError('film ledger')
    return int(born.sum()),int(dry.sum()),int(rewet.sum()),lost

class March:
    def __init__(self,scene,cap=None,heat=None):
        self.scene=scene
        self.d=d=scene.d.private()
        self.g=scene.geom
        self.cfg=cfg=scene.cfg
        self.PS=LocalHeat('pressure',1,1.e-8)
        self.ES=(heat or LocalHeat)('heat',2,1.e-12)
        self.faces=Paired(d)
        self.bound=RapidBounded(d)
        if cap is None:
            from cap5 import Capillary
            cap=Capillary(d,theta_deg=cfg.theta_deg,dynamic=cfg.dynamic,sigma=cfg.sigma)
        self.cap=cap
        self.last_matrix=None
    def step(self,s,dt,keep_matrix=False):
        if not 0.<dt<1.:raise ValueError('invalid timestep')
        start=now()
        records=[]; failed=[]
        def run(z,h,n):
            # Stage every field and every film event on a disposable branch.
            try:
                z2,r=self._once(z.fork(),h,keep_matrix)
            except RetryStep as why:
                failed.append(str(why))
                for obj in (self.PS,self.ES): obj.lu=None;obj.x=None
                self.last_matrix=None
                if n>=self.cfg.max_halvings or len(failed)>1023:
                    raise ArithmeticError(('subdivision exhausted',z.wall.age,h,str(why))) from why
                return run(run(z,h*.5,n+1),h*.5,n+1)
            records.append(r)
            return z2
        end=run(s,dt,0)
        end.wall.step=s.wall.step+1
        final=records[-1].copy()
        if len(records)>1:
            for k in ('left','right','macro','ml'):
                final[k]=sum(r[k]*r['dt'] for r in records)/dt
            for k in ('gas_err','heat_err','p_res','T_res','mu_res','vof_error','cell_mass_defect','cfl','peak_source_co','peak_donor','umax'):
                final[k]=max(r[k] for r in records)
            for k in ('limit','born','dry','rewet','mixture_defect','clip_m2','reproject','source_s','cap_s','projection_mom_s','advection_s','heat_commit_s','p_s','heat_s'):
                final[k]=sum(r[k] for r in records)
        final.update(step=end.wall.step,dt=dt,min_dt=min(r['dt'] for r in records),substeps=len(records),
                     rejected=len(failed),retry_first=failed[0] if failed else '',total_s=now()-start)
        return end,final
    def _once(self,s,dt,keep_matrix):
        d=self.d; g=self.g; cfg=self.cfg; ps=self.PS; es=self.ES
        move=self.faces; advector=self.bound
        a=s.a; T=s.T; U=s.U; f=s.wall; fw=f.cell
        if f.pending or not f.ready or not np.array_equal(a[fw],f.alpha):raise ValueError('invalid wall history')
        tic=now(); eps=1.e-5
        front=g.update(a,eps=eps)
        raw,missing=g.rates(front,a,T)
        if missing:raise ArithmeticError(('no liquid sample',missing))
        cells=front.host
        ma,mf,vol,mdot,overlap,nlimit=sources(d,f,front,raw,a,dt,cfg.film)
        # Source and available MACRO donor ratios select h only. The film
        # has its own thickness state and never consults a donor volume.
        local=add(d.N,cells,np.abs(ma))+add(d.N,fw,np.abs(mf))
        co=float(np.max(local*dt/(d.area*V)))
        den=d.area[cells]*np.where(ma>=0,(1-a[cells])*L,a[cells]*V)
        donor_ratio=float(np.max(dt*np.abs(ma)/den,initial=0.))
        if not np.isfinite(co+donor_ratio):raise ArithmeticError('nonfinite source')
        if co>cfg.source_co or donor_ratio>1:raise RetryStep(('source dt',co,donor_ratio))
        tm=now(); jump,rm,cd=self.cap.compute(a,front,U,dt)
        if jump.shape!=d.LF.shape or rm.shape!=fw.shape or not np.isfinite(jump).all():raise ValueError('capillary geometry')
        tc=now()
        A,w,ow=d.weights(a)
        qold=s.q; oold=s.out
        reset=qold is None
        move.accepted_af=s.af
        if reset:
            # Cold or remeshed. Project interpolated velocity, instead of using
            # a pressure impulse as an instantaneous absolute pressure.
            q0,o0=move.interp(U)
            init=factor(A)
            pi=init.solve(vol[d.fl]-diff(d.n,d.pu,d.pv,q0)-add(d.n,d.po,o0))
            dq0=w*(pi[d.pu]-pi[d.pv]);do0=ow*pi[d.po]
            qold=q0+dq0;oold=o0+do0
            U=U+move.recover(dq0,do0)
            ps.lu=init
            move.accepted_af=geometric_start(d,advector,qold,dt,a,front)
        elif s.af is None:raise ValueError('missing geometric flux history')
        rho=L*(1-a[d.fl])+V*a[d.fl]
        M=d.area[d.fl]*rho
        divm,divp=move.transport(qold,oold,rho,U)
        adv=divp-divm[:,None]*U
        du,muerr,visc=move.viscous(a[d.fl],M,U,dt,adv+mdot[:,None]*U,3)
        dq,do=move.interp(du)
        trial=asm.hydro(dt,d.D1,d.D2,d.LF,w,d.ny,qold,dq)-dt*w*jump
        to=oold+do
        rhs=(vol[d.fl]-diff(d.n,d.pu,d.pv,trial)-add(d.n,d.po,to))/dt
        p=ps.solve(A,rhs)
        q=trial+dt*w*(p[d.pu]-p[d.pv]);out=to+dt*ow*p[d.po]
        proj=move.recover(q-qold-dq,out-oold-do)
        tan=now()
        an,donor,cfl,div=asm.vapour(dt,d.area,d.u,d.v,q,d.oi,out,a,cells,ma,fw,mf,vol)
        if not np.isfinite(cfl) or cfl>.45:raise RetryStep(('CFL',cfl))
        if an.min()<-1e-9 or an.max()>1+1e-9:raise RetryStep('upwind bound')
        an,af,diag=advector.apply(q,donor,dt,a,an,front,g,eps)
        err=asm.checkvap(dt,d.area,d.u,d.v,q,d.oi,out,a,cells,ma,fw,mf,af,an)
        if err>1e-12 or an.min()<-1e-9 or an.max()>1+1e-9:raise RetryStep(('VOF',err))
        correction=np.abs(np.clip(an,0,1)-an)@d.area
        np.clip(an,0,1,out=an)
        mm,pp=move.transport(q,out,rho,U,af)
        Un,massdef,momdef=asm.update_mom(d.fl,d.area,an,U,dt,M,mm,mdot,pp,visc,proj)
        if not np.isfinite(Un).all() or maxabs(Un)>100:raise RetryStep('velocity')
        tv=now()
        cp=d.cap(a)
        eo=np.maximum(0,out)*cp[d.oi]/d.area[d.oi]*T[d.oi]
        b,cp2,cond=asm.heat(dt,d.area,T,cp,an,q,af,d.u,d.v,donor,d.oi,eo,cells,ma,f.solid,mf,d.heat,d.solid,d.i,d.j,d.length,d.di,d.dj)
        cond[f.ids]*=1-f.film_fraction
        B=d.E.update(cp2,dt*cond)
        T2=es.solve(B,b)
        if keep_matrix:self.last_matrix=(A.copy(),rhs.copy(),p.copy(),B.copy(),b.copy(),T2.copy())
        if not np.isfinite(T2).all() or maxabs(T2)>50:raise RetryStep('temperature')
        net=ma.sum()+mf.sum()
        gas=abs(V*(d.area@(an-a)/dt+np.maximum(0,out)@a[d.oi])-net)/max(1e-30,abs(net))
        heat=abs((cp2*T2-cp*T).sum()/dt+eo.sum()+H*net-d.heat.sum())/d.heat.sum()
        flux=float(out@np.where(out>=0,(1-a[d.oi])*L+a[d.oi]*V,L))
        # Evaluate inventory differences before summation to avoid cancellation.
        defect=float((V-L)*(d.area@(an-a))+dt*(flux-mdot.sum()))
        born,dry,rewet,lost=commit(d,f,an,T2,rm,cfg.film)
        if not max(gas,heat)<1.e-4 or muerr>2e-10 or ps.log[-1]['residual']>1e-8 or es.log[-1]['residual']>1e-12:
            raise ArithmeticError(('balance/residual',gas,heat,muerr))
        rec=dict(peak_source_co=co,peak_donor=donor_ratio,time=f.age,step=f.step,dt=dt,pressure=maxabs(p),umax=np.linalg.norm(Un,axis=1).max(),
                 cfl=cfl,heat_err=heat,gas_err=gas,mixture_defect=defect,cell_mass_defect=massdef,
                 p_res=ps.log[-1]['residual'],T_res=es.log[-1]['residual'],mu_res=muerr,
                 left=ma[front.mx<0].sum(),right=ma[front.mx>=0].sum(),macro=ma.sum(),ml=mf.sum(),
                 liquid_film=L*(f.A@f.delta),active=int(f.mask.sum()),born=born,dry=dry,rewet=rewet,
                 untag=lost,overlap=overlap,limit=nlimit,segments=len(cells),vof_error=err,
                 clip_m2=correction,gas_m2=d.area@an,minK=T2.min()+TS,maxK=T2.max()+TS,
                 source_s=tm-tic,cap_s=tc-tm,projection_mom_s=tan-tc,advection_s=tv-tan,
                 heat_commit_s=now()-tv,p_s=ps.log[-1]['seconds'],heat_s=es.log[-1]['seconds'],
                 total_s=now()-tic,reproject=int(reset),**cd)
        return State(an,T2,Un,f,q,out,af,p),rec

