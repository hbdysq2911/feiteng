"""3-D Cartesian finite-volume two-pit research demonstrator. SI units; no Fluent dependency.
Fluid volume is in m3, interfacial areas in m2, face fluxes in m3/s and rates in kg/s.
Host temperature, independent microlayer, uncut source terms and coupled step rejection.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import argparse, csv, json, math, sys, tempfile, time
from pathlib import Path
import numpy as np
from scipy import sparse, ndimage
from scipy.sparse.linalg import spsolve

TS=373.12429580541163
RV,RL,RS=.5542,998.2,8978.
CV,CL,CS=1897.813619,4182.,381.
KV,KL,KS=.0261,.6,387.6
MV,ML=1.34e-5,.001003
H=2256400.
K=.12196238460574935
RI=1./(K*H)
DRY=1.e-9
SIG=.05891
EPS=1.e-5
VERSION='V6-3D-host-independent-1'

class Retry(Exception):
    """Reject an entire joint fluid, heat, VOF and wall step without any mutation."""

def add(n,i,x):
    return np.bincount(i,weights=x,minlength=n)
def div(n,i,j,x):
    return add(n,i,x)-add(n,j,x)
def maxabs(x):
    return float(np.max(np.abs(x),initial=0.))
def rho(a):
    return RL*(1-a)+RV*a
def cv(a):
    return RL*CL*(1-a)+RV*CV*a
def conduct(a):
    return KL*(1-a)+KV*a

def cdf(t,width):
    """CDF and derivative for a sum of up to 3 independent uniform intervals.
    Closed forms integrate a 2-D trapezoid along the largest component.
    Works for cuts nearly parallel to the coordinate axes.
    """
    a,b,c=np.sort(width,axis=1).T
    if np.any(c<=0.):raise ValueError("zero normal")
    total=a+b+c
    q=np.minimum(t,total-t)
    pos=np.maximum(q,0.)
    def integ(x):
        x=np.maximum(0.,x)
        safe_a=np.where(a>0,a,1.)
        safe_b=np.where(b>0,b,1.)
        y=np.minimum(x,a+b)
        left=y<=a
        right=y>=b
        tail=a+b-y
        h=np.where(left,y**3/(6*safe_a*safe_b),
                   np.where(right,y-.5*(a+b)+tail**3/(6*safe_a*safe_b),
                           (.5*y*(y-a)+a*a/6)/safe_b))
        g=np.where(left,y*y/(2*safe_a*safe_b),
                   np.where(right,1-tail*tail/(2*safe_a*safe_b),
                            (y-.5*a)/safe_b))
        return h+np.maximum(x-a-b,0.),g
    h,g=integ(pos)
    h2,g2=integ(pos-c)
    vol=(h-h2)/c
    der=(g-g2)/c
    line=b==0.
    vol[line]=pos[line]/c[line]
    der[line]=(q[line]>=0.)/c[line]
    return np.where(t>total*.5,1-vol,vol),der

def plic(alpha,n,d):
    """Return threshold in mirrored unit coordinates and actual cut area."""
    if np.any((alpha<=0)|(alpha>=1)):raise ValueError('mixed cells required')
    widths=np.abs(n)
    if np.any(np.abs(np.linalg.norm(n,axis=1)-1)>1e-8):raise ValueError('unit normals')
    lo=np.zeros_like(alpha);hi=np.sum(widths,axis=1)
    for _ in range(41):
        t=.5*(lo+hi)
        a,_=cdf(t,widths)
        lo=np.where(a<alpha,t,lo)
        hi=np.where(a>=alpha,t,hi)
    t=.5*(lo+hi)
    a,der=cdf(t,widths)
    if maxabs(a-alpha)>1.e-10 or np.any(der<=0):raise ArithmeticError('PLIC geometry')
    return t,d*d*der

def macro_rate(superheat,host,area,covered):
    # No temperature fit, sampling, blending, smoothing or donor clipping.
    return K*superheat[host]*area*(1-covered[host])

def film_plan(delta,tw,dt,Aw):
    """Integrate heat depletion with the film's own dry endpoint, no local VOF cap."""
    on=(delta>DRY)&(tw>0.)
    b=KL*RI
    x=delta+b
    budget=2*KL*dt*np.maximum(tw,0.)/(RL*H)
    loss=budget/(x+np.sqrt(np.maximum(0.,x*x-budget)))
    dry_budget=x*x-(DRY+b)**2
    new=np.where(on,np.where(budget>=dry_budget,DRY,np.maximum(DRY,delta-loss)),delta)
    eta=np.where(on,np.minimum(1.,dry_budget/np.where(on,budget,1.)),0.)
    return new,RL*Aw*(delta-new)/dt,eta

def film_commit(s,wall,trial,grad,rm,joined,eligible,dt,Aw):
    """Film thickness, wet counter and independent mass accounts on each wall face."""
    prev=s['prev']; delta=s['delta']
    dry=(trial<=DRY)&(delta>DRY)
    wet=wall<=.10
    wet_count=np.where(wet,np.minimum(2,s['wet_count']+1),0)
    d=trial.copy()
    rewet=wet&(d>DRY)
    returned=np.where(rewet,d*RL*Aw,0.)
    d[rewet]=0.
    da=wall-prev
    sweep=(prev<.5)&(wall>=.5)&(da>=1.e-4)
    speed=da/(dt*np.maximum(grad,1.))
    ca=ML*speed/SIG
    pred=1.34*rm*np.maximum(ca,0.)**(2./3.)
    born=sweep&(d<=DRY)&s['wet_ok']&eligible&joined&(grad>=1.)&(ca>=1.e-8)&(ca<=.01)
    born&=(rm>=2*np.sqrt(Aw))&(rm<=.005)&(pred>DRY)
    returned[born]+=RL*Aw*d[born]
    d[born]=pred[born]
    result=dict(prev=wall.copy(),wet_count=wet_count,delta=d,
                wet_ok=((wet_count>=2)|(s['wet_ok']&(wall<.5)))&(d<=DRY),
                born=s['born']+born,rewet=s['rewet']+rewet,dry=s['dry']+dry,
                deposit=s['deposit']+np.where(born,RL*Aw*pred,0.),
                evap=s['evap']+RL*Aw*(delta-trial),returned=s['returned']+returned)
    ledger=result['deposit']-result['evap']-result['returned']-RL*Aw*d
    if maxabs(ledger)>1.e-17 or not np.isfinite(ledger).all():raise ArithmeticError("film ledger")
    return result

def matrix(N,i,j,coeff,diag):
    diagonal=diag+add(N,i,coeff)+add(N,j,coeff)
    nodes=np.arange(N)
    return sparse.coo_matrix((np.r_[diagonal,-coeff,-coeff],
        (np.r_[nodes,i,j],np.r_[nodes,j,i])),shape=(N,N)).tocsr()
def solve(mat,rhs):
    x=spsolve(mat,rhs)
    rel=np.linalg.norm(mat@x-rhs)/max(1.e-30,np.linalg.norm(rhs))
    if not np.isfinite(x).all() or not rel<1e-8:raise ArithmeticError(('solver residual',rel))
    return x,rel

class Volume:
    def __init__(self,refine=1):
        if refine not in (1,2):raise ValueError("refinement must be 1 or 2")
        self.refine=refine
        self.d=d=2.e-4/refine
        self.V=d**3;self.A=d**2
        self.shape=tuple(refine*k for k in (28,14,14))
        self.N=N=math.prod(self.shape)
        ids=np.arange(N).reshape(self.shape)
        x,y,z=np.indices(self.shape).astype(float).reshape(3,-1)
        x=d*(x+.5)-.0028;y=d*(y+.5)-.0014;z=d*(z+.5)-.001
        self.x,self.y,self.z=x,y,z
        radius=.0004
        hole=np.minimum((x-.0012)**2+y*y,(x+.0012)**2+y*y)<radius**2
        self.pit=hole&(z<0)&(z>-.0006)
        fluid=(z>0)|self.pit
        self.solid=~fluid
        self.fl=fl=np.flatnonzero(fluid)
        self.n=n=fl.size
        self.index=ix=np.full(N,-1,dtype=int);ix[fl]=np.arange(n)
        s=[];t=[];ax=[]
        for k in range(3):
            pr=np.moveaxis(ids,k,0)
            s.append(pr[:-1].ravel());t.append(pr[1:].ravel());ax.append(np.full(pr[:-1].size,k))
        self.i=i=np.concatenate(s);self.j=j=np.concatenate(t);axis=np.concatenate(ax)
        ff=fluid[i]&fluid[j]
        self.u=u=ix[i[ff]];self.v=v=ix[j[ff]];self.k=k=axis[ff]
        self.oi=ix[ids[:,:,-1].ravel()]
        self.heater=ids[:,:,0].ravel()
        self.wallid=fi=np.flatnonzero(fluid[i]!=fluid[j])
        self.w=w=ix[np.where(fluid[i[fi]],i[fi],j[fi])]
        self.cu=np.where(fluid[i[fi]],j[fi],i[fi])
        self.wk=axis[fi]
        # Symmetry reflection for missing neighbours in scalar gradient calculations.
        self.lo=np.tile(np.arange(n)[:,None],(1,3));self.hi=self.lo.copy()
        self.lo[v,k]=u;self.hi[u,k]=v
        ctr=np.arange(n)[:,None]
        self.walls=((self.lo==ctr).sum(1)+(self.hi==ctr).sum(1))
        self.walls[self.oi]-=1
        # Prevent ambiguous deposits on staircase corners with intersecting walls.
        self.unique=np.bincount(w,minlength=n)[w]==1
        self.valid=self.unique.copy()
        trip=np.zeros((n,3),bool);trip[w,self.wk]=True
        for b in range(3):
            tangent=self.wk!=b
            self.valid&=~tangent|(trip[self.lo[w,b],self.wk]&trip[self.hi[w,b],self.wk])
        self.top_z=-9.81
    def seed(self):
        d=self.d;fl=self.fl
        x,y,z=self.x[fl],self.y[fl],self.z[fl]
        a=np.zeros(self.n)
        a[self.pit[fl]]=1.
        # Equal 0.65 mm hemispheres over two equal cylindrical pits.
        r=.00065
        for cx in [-.0012,.0012]:
            dist=np.sqrt((x-cx)**2+y**2+z**2)
            a[(z>0)&(dist<r-.87*d)]=1.
            cut=np.flatnonzero((z>0)&(abs(dist-r)<=.87*d))
            xyz=(np.indices((12,12,12)).reshape(3,-1)+.5)/12.-.5
            for group in np.array_split(cut,max(1,len(cut)//100)):
                val=sum((p[group,None]+d*q[None,:])**2 for p,q in zip((x-cx,y,z),xyz))
                a[group]=(val<=r*r).mean(axis=1)
        th=np.full(self.N,5.)
        th[fl]=(1.-a)*4.2*np.exp(-np.maximum(0,z)/.00035)+a*.1
        wa=a[self.w]
        Z=np.zeros_like(wa)
        return dict(alpha=a,theta=th,U=np.zeros((self.n,3)),prev=wa,wet_count=(wa<=.1).astype(int)*2,
                    wet_ok=wa<=.1,delta=Z,born=Z.astype(int),rewet=Z.astype(int),dry=Z.astype(int),
                    deposit=Z.copy(),evap=Z.copy(),returned=Z.copy(),time=0.,step=0)
    def grad(self,f):
        return (f[self.hi]-f[self.lo])/(2*self.d)
    def geometry(self,a):
        g=self.grad(a)
        gn=np.linalg.norm(g,axis=1)
        # A roundoff gradient in a pure cell must not become a unit normal.
        # This is a geometry resolution test, independent of the thermal law.
        resolved=gn*self.d>1.e-10
        n=np.zeros_like(g)
        n[resolved]=-g[resolved]/gn[resolved,None]
        host=np.flatnonzero((a>EPS)&(a<1.-EPS))
        if not np.all(resolved[host]):raise ArithmeticError('mixed cell with undefined normal')
        cut,area=plic(a[host],n[host],self.d)
        J=np.stack([self.grad(n[:,b]) for b in range(3)],axis=1)
        kap=np.trace(J,axis1=1,axis2=2)
        w=self.w
        nw=n[w]
        t=np.eye(3)[self.wk]
        dot=(t*nw).sum(1)
        t=t-dot[:,None]*nw
        mag=np.linalg.norm(t,axis=1)
        t/=np.maximum(1.e-30,mag[:,None])
        kn=np.einsum('ij,ijk,ik->i',t,J[w],t)
        radius=np.zeros_like(kn)
        ok=(mag>.01)&(np.abs(kn)>1.e-8)&(gn[w]>1.e-9)&(a[w]>EPS)&(a[w]<1.-EPS)
        radius[ok]=1./abs(kn[ok])
        gt=g[w].copy()
        gt[np.arange(len(w)),self.wk]=0.
        return host,n,cut,area,kap,radius,np.linalg.norm(gt,axis=1)
    def connect(self,a):
        body=np.zeros(self.N,bool)
        body[self.fl]=a>.5
        lab,_=ndimage.label(body.reshape(self.shape))
        ids=lab.ravel()[self.pit]
        return np.isin(lab.ravel()[self.fl[self.w]],ids[ids>0])
    def surface(self,s):
        tc=s['theta'][self.cu]
        rs=self.d*.5/KS
        rf=s['delta']/KL+RI
        return tc*rf/(rs+rf)
    def plan(self,s,h):
        a=s['alpha'];T=s['theta']
        geo=self.geometry(a)
        host,n,cut,area,kappa,rm,gt=geo
        trial,mf,eta=film_plan(s['delta'],self.surface(s),h,self.A)
        cover=np.zeros(self.n)
        np.maximum.at(cover,self.w,eta)
        ma=macro_rate(T[self.fl],host,area,cover)
        mass=add(self.n,host,ma)
        film=add(self.n,self.w,mf)
        S=mass*(1/RV-1/RL)+film/RV
        src_Co=h*maxabs(np.abs(mass)+film)/(RV*self.V)
        if src_Co>.30:raise Retry('source Co')
        return geo,trial,eta,mass,film,S,mf,src_Co

    def fct(self,a,dt,geo,lo,q,up):
        host,n,cut=geo[:3]
        index=np.full(self.n,-1,int);index[host]=np.arange(len(host))
        af=a[up].copy()
        ix=np.flatnonzero((index[up]>=0)&(abs(q)>0.))
        if not len(ix):return lo,af,0
        k=self.k[ix]; key=index[up[ix]]
        r=np.arange(len(ix))
        w=np.abs(n[up[ix]])
        fraction=abs(q[ix])*dt/self.V
        shift=np.where(q[ix]*n[up[ix],k]>0.,(1-fraction)*w[r,k],0.)
        w[r,k]*=fraction
        swept=cdf(cut[key]-shift,w)[0]
        if swept.min()<-1e-12 or swept.max()>1.+1e-12:raise ArithmeticError('swept volume')
        delta=swept-af[ix]
        corr=dt*q[ix]*delta/self.V
        i=self.u[ix];j=self.v[ix]
        loss=np.where(corr>=0,i,j);gain=np.where(corr>=0,j,i)
        outgoing=add(self.n,loss,abs(corr))
        incoming=add(self.n,gain,abs(corr))
        rem=np.maximum(0.,lo)/np.maximum(outgoing,1.e-60)
        room=np.maximum(0.,1.-lo)/np.maximum(incoming,1.e-60)
        beta=np.minimum(1.,np.minimum(rem[loss],room[gain]))
        af[ix]+=delta*beta
        return lo-div(self.n,i,j,beta*corr),af,int((beta<1).sum())

    def step(self,s,h):
        if not np.isfinite(h) or h<=0:raise ValueError('invalid time step')
        if h>.25*math.sqrt((RL+RV)*self.d**3/(math.pi*SIG)):raise Retry('capillary dt')
        d=self.d;V=self.V;A=self.A;fl=self.fl;n=self.n
        w=self.w;cu=self.cu;u=self.u;v=self.v;k=self.k;o=self.oi
        a=s['alpha'];th=s['theta'];U=s['U']
        geo,trial,eta,mass,film,S,mf,src=self.plan(s,h)
        host,norm,cut,area,kap,rm,gt=geo
        r=rho(a)
        # Pressure conductance on distances d/2 either side.
        g=2*d/(r[u]+r[v])
        go=2*d/r[o]
        M=V*r
        mu=(1-a)*ML+a*MV
        mu_face=2*d*mu[u]*mu[v]/(mu[u]+mu[v])
        visc_diag=2*d*mu*self.walls
        if np.max(h*(add(n,u,mu_face)+add(n,v,mu_face)+visc_diag)/M)>.38:raise Retry('viscosity')
        # Explicit viscous force in kg m/s2. Upwind momentum uses matched mass flux.
        Fmu=np.column_stack([div(n,u,v,mu_face*(j[v]-j[u]))-visc_diag*j for j in U.T])
        def transport(F,Fo):
            return div(n,u,v,F)+add(n,o,Fo)
        if 'q' in s:
            qo=s['q'];oo=s['out']
            m0=qo*rho(s['af'])
            up0=np.where(qo>=0,u,v)
            mout=oo*np.where(oo>=0,r[o],RL)
            pdiv=np.column_stack([transport(m0*b[up0],np.maximum(mout,0.)*b[o]) for b in U.T])
            Fadv=pdiv-(transport(m0,mout)-film)[:,None]*U
        else:
            qo=np.zeros(len(u))
            oo=np.zeros(len(o));Fadv=np.zeros_like(U)
        du=h*(Fmu-Fadv)/M[:,None]
        qstar=qo+.5*A*(du[u,k]+du[v,k])
        outstar=oo+A*du[o,2]
        # Axisymmetric 1/r terms are absent. Kappa is the sum of the two principal curvatures.
        face_k=.5*(kap[u]+kap[v])
        capillary=SIG*face_k*(a[u]-a[v])
        hydro=self.top_z*(k==2)*(.5*(r[u]+r[v])-RL)*d
        qstar+=h*g*(hydro-capillary)
        Ap=matrix(n,u,v,g,add(n,o,go))
        # The first correction also contains the compatible-start impulse.
        p,resP=solve(Ap,(S-transport(qstar,outstar))/h)
        q=qstar+h*g*(p[u]-p[v]);out=outstar+h*go*p[o]
        residual=h*maxabs(transport(q,out)-S)/V
        if residual>1.e-10:raise ArithmeticError(('face continuity',residual))
        up=np.where(q>=0,u,v)
        courant=h*maxabs(add(n,up,abs(q))+add(n,o,np.maximum(out,0.)))/V
        if courant>.40:raise Retry('fluid Co')
        vap_out=np.maximum(out,0.)*a[o]
        # Limit geometric antidiffusive transport only. No operation modifies mass or film rates.
        lo=a+h*((mass+film)/RV-transport(q*a[up],vap_out))/V
        if lo.min()<-1.e-11 or lo.max()>1.+1.e-11:raise Retry('upwind bound')
        an,af,nlimited=self.fct(a,h,geo,lo,q,up)
        if an.min()<-1.e-11 or an.max()>1.+1.e-11:raise Retry('VOF bound')
        if maxabs(an-a-h*((mass+film)/RV-transport(q*af,vap_out))/V)>1.e-12:raise ArithmeticError('VOF flux mismatch')
        # Only machine-level VOF roundoff.
        newa=np.clip(an,0.,1.)
        roundoff=V*abs(newa-an).sum()
        mv=q*rho(af)
        mo=out*np.where(out>=0,r[o],RL)
        Fp=np.column_stack([transport(mv*b[up],np.maximum(mo,0.)*b[o]) for b in U.T])
        cellerr=maxabs(V*(rho(newa)-r)+h*(transport(mv,mo)-film))
        if cellerr>1.e-10*V*RL:raise ArithmeticError('cell mass residual')
        # Correct velocity with the pressure/gravity/capillary part of the projected face increment.
        ft=(q-qo-.5*A*(du[u,k]+du[v,k]))/A
        inc=np.empty_like(U)
        for b in range(3):
            sel=k==b
            inc[:,b]=.5*(add(n,u[sel],ft[sel])+add(n,v[sel],ft[sel]))
        inc[o,2]+=.5*((out-oo)/A-du[o,2])
        Un=(M[:,None]*U+h*(Fmu-Fp))/(V*rho(newa))[:,None]+inc
        if not np.isfinite(Un).all() or maxabs(Un)>100:raise Retry('velocity')
        i=self.i;j=self.j
        C0=np.full(self.N,RS*CS*V);C0[fl]=V*cv(a)
        C=C0.copy();C[fl]=V*cv(newa)
        conductivity=np.full(self.N,KS);conductivity[fl]=conduct(newa)
        thermal=2*d*conductivity[i]*conductivity[j]/(conductivity[i]+conductivity[j])
        thermal[self.wallid]*=1-eta
        rhs=C0*th
        heater=50000.*A
        rhs[self.heater]+=h*heater
        Eout=np.maximum(out,0.)*cv(a[o])*th[fl[o]]
        rhs[fl]-=h*(H*mass+transport(q*cv(af)*th[fl[up]],Eout))
        rhs-=h*add(self.N,cu,H*mf)
        T,resT=solve(matrix(self.N,i,j,h*thermal,C),rhs)
        if maxabs(T)>60.:raise Retry('temperature')
        # New geometrical state will be reconstructed at the next step. Gradients here use new alpha.
        gnew=self.grad(newa)[w]
        gnew[np.arange(len(w)),self.wk]=0.
        wall=film_commit(s,newa[w],trial,np.linalg.norm(gnew,axis=1),rm,self.connect(newa),self.valid,h,A)
        new=dict(alpha=newa,theta=T,U=Un,q=q,af=af,out=out,p=p,step=s['step']+1,time=s['time']+h,**wall)
        gas_error=RV*(V*(newa-a).sum()+h*vap_out.sum())-h*(mass.sum()+film.sum())
        energy_error=(C*T-C0*th).sum()+h*(H*(mass.sum()+film.sum())+Eout.sum()-heater*len(self.heater))
        if abs(gas_error)>1e-11*max(h*(abs(mass).sum()+film.sum()),RV*V):raise ArithmeticError('global vapour')
        if abs(energy_error)>1.e-10*max(1.e-9,(C0*abs(th)).sum()):raise ArithmeticError('global enthalpy')
        rec=dict(step=int(new['step']),time_s=float(new['time']),dt_s=h,source_co=src,fluid_co=courant,
                 fragments=len(host),interface_m2=float(area.sum()),macro_kg_s=float(mass.sum()),
                 film_kg_s=float(mf.sum()),evap_kg_s=float(np.maximum(mass,0).sum()),
                 cond_kg_s=float(-np.minimum(mass,0).sum()),active_faces=int((eta>0).sum()),
                 births=int((wall['born']-s['born']).sum()),dry=int((wall['dry']-s['dry']).sum()),
                 rewets=int((wall['rewet']-s['rewet']).sum()),pressure_absmax_Pa=maxabs(p),
                 peak_speed_m_s=float(np.linalg.norm(Un,axis=1).max()),vapour_m3=float(V*newa.sum()),
                 gas_error_kg=float(gas_error),energy_error_J=float(energy_error),cell_mass_error_kg=cellerr,
                 p_rel=float(resP),heat_rel=float(resT),temperature_min_K=float(T.min()+TS),
                 temperature_max_K=float(T.max()+TS),vof_transport_limited=nlimited,roundoff_m3=float(roundoff))
        return new,rec

    def integrate(self,s,seconds,dt_max,dt_min=1.e-14):
        if not all(math.isfinite(v) and v>0 for v in (seconds,dt_max,dt_min)) or dt_min>dt_max:
            raise ValueError('time range')
        end=s['time']+seconds
        if not end>s['time']:raise ValueError('unrepresentable duration')
        h=dt_max
        records=[];rejects=[]
        while end-s['time']>max(1.e-23,abs(end)*4.e-15):
            left=end-s['time']
            if left<h-8*math.ulp(end):h=left
            if h<dt_min:raise ArithmeticError(('substep floor',s['time'],h,rejects[-1:]))
            try:new,rec=self.step(s,h)
            except Retry as err:
                rejects.append(dict(time_s=s['time'],dt_s=h,reason=str(err)))
                h*=.5
                continue
            records.append(rec)
            s=new
            h=min(dt_max,1.25*h)
        return s,records,rejects

    def save(self,path,s):
        with path.open('xb') as f:np.savez_compressed(f,version=VERSION,refine=self.refine,**s)
    def load(self,path):
        with np.load(path,allow_pickle=False) as a:
            if a['version'].item()!=VERSION or a['refine'].item()!=self.refine:raise ValueError('wrong mesh or physics')
            s={k:v for k,v in a.items() if k not in ('refine','version')}
        for k in ['step','time']:s[k]=s[k].item()
        pattern=dict(self.seed(),p=np.empty(self.n),q=np.empty(len(self.u)),out=np.empty(len(self.oi)),af=np.empty(len(self.u)))
        for k,v in pattern.items():
            if np.shape(s[k])!=np.shape(v) or not np.isfinite(s[k]).all():raise ValueError('invalid '+k)
        if not np.array_equal(s['prev'],s['alpha'][self.w]) or np.any(s['delta']<0.) or s['alpha'].max()>1 or s['alpha'].min()<0:raise ValueError('invalid state')
        if maxabs(s['deposit']-s['evap']-s['returned']-RL*self.A*s['delta'])>1.e-17:raise ValueError('invalid film balance')
        return s

def report(path,grid,s,history,rejects,options):
    grid.save(path/'accepted.npz',s)
    with (path/'steps.csv').open('x',encoding='utf-8',newline='') as f:
        table=csv.DictWriter(f,fieldnames=list(history[0]))
        table.writeheader()
        table.writerows(history)
    record=dict(version=VERSION,args=options,cells=grid.N,fluid_cells=grid.n,copper_cells=grid.N-grid.n,
                wall_faces=len(grid.w),accepted=len(history),rejected=rejects,last=history[-1])
    with (path/'summary.json').open('x',encoding='utf8') as f:json.dump(record,f,indent=2,allow_nan=False)
def output(tag):
    folder=Path(__file__).resolve().parent/'results'
    folder.mkdir(exist_ok=True)
    return Path(tempfile.mkdtemp(prefix=tag+'_',dir=folder))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--refine',type=int,choices=(1,2),default=1)
    p.add_argument('--duration-ns',type=float,default=125.)
    p.add_argument('--max-ns',type=float,default=31.25)
    p.add_argument('--resume',type=Path)
    a=p.parse_args()
    g=Volume(a.refine)
    s=g.load(a.resume) if a.resume else g.seed()
    folder=output('run')
    start=time.perf_counter()
    s,history,rejects=g.integrate(s,a.duration_ns*1.e-9,a.max_ns*1.e-9)
    report(folder,g,s,history,rejects,dict(duration_ns=a.duration_ns,max_ns=a.max_ns,refine=a.refine,
                           resume=str(a.resume or ''),elapsed_s=time.perf_counter()-start))
    print('3D',folder,'accepted',len(history),'rejected',len(rejects),'time',s['time'])
if __name__=='__main__':main()
