"""Merge pointwise CPU assembly and face passes. Same signs, donors and order within each scatter."""
import numpy as np
from numba import njit
from compatible import L,V,CL,CV,H,KL,KV,KC
@njit(cache=True,nogil=True)
def hydro(dt,d1,d2,lf,w,ny,qold,dq):
    z=np.empty_like(qold)
    for k in range(len(z)):
        ds=d1[k]+d2[k]
        rhoh=lf[k]/(w[k]*ds)
        z[k]=qold[k]+dq[k]+(-dt*9.81*(rhoh-L)*ny[k]*ds*w[k])
    return z
@njit(cache=True,nogil=True)
def vapour(dt,area,u,v,q,oi,out,a,cells,ma,fw,mf,vol):
    N=len(a);loss=np.zeros(N);gain=np.zeros(N);cfl=np.zeros(N)
    div1=np.zeros(N);div2=np.zeros(N)
    donor=np.empty_like(u)
    for k in range(len(q)):
        i=u[k];j=v[k];f=q[k]
        h=i if f>=0. else j
        donor[k]=h;g=f*a[h]
        cfl[h]+=abs(f)
        loss[i]+=g;gain[j]+=g
        div1[i]+=f;div2[j]+=f
    src=np.zeros(N);sink=np.zeros(N);op=np.zeros(N);vo=np.zeros(N)
    for k in range(len(cells)):src[cells[k]]+=ma[k]/V
    for k in range(len(fw)):src[fw[k]]+=mf[k]/V
    for k in range(len(oi)):
        i=oi[k];f=max(out[k],0.)
        sink[i]+=f*a[i];op[i]+=f;vo[i]+=out[k]
    z=np.empty_like(a);mc=0.
    for i in range(N):
        mc=max(mc,(cfl[i]+op[i])/area[i])
        z[i]=a[i]+dt*(src[i]-(loss[i]-gain[i])-sink[i])/area[i]
        div1[i]=div1[i]-div2[i]+vo[i]-vol[i]
    return z,donor,dt*mc,div1
@njit(cache=True,nogil=True)
def checkvap(dt,area,u,v,q,oi,out,a,cells,ma,fw,mf,af,an):
    N=len(a);loss=np.zeros(N);gain=np.zeros(N)
    for k in range(len(q)):
        h=q[k]*af[k];loss[u[k]]+=h;gain[v[k]]+=h
    src=np.zeros(N);sink=np.zeros(N)
    for k in range(len(cells)):src[cells[k]]+=ma[k]/V
    for k in range(len(fw)):src[fw[k]]+=mf[k]/V
    for k in range(len(oi)):sink[oi[k]]+=max(out[k],0.)*a[oi[k]]
    e=0.
    for i in range(N):
        r=a[i]-an[i]+dt*(src[i]-(loss[i]-gain[i])-sink[i])/area[i]
        if not np.isfinite(r):raise ArithmeticError('VOF audit nonfinite')
        e=max(e,abs(r))
    return e
@njit(cache=True,nogil=True)
def heat(dt,area,T,Cp,an,q,af,u,v,donor,oi,eo,cells,ma,cw,mf,heater,solid,i,j,length,di,dj):
    n=len(an);left=np.zeros(n);right=np.zeros(n)
    for k in range(len(u)):
        h=q[k]*((1.-af[k])*L*CL+af[k]*V*CV)*T[donor[k]]
        left[u[k]]+=h;right[v[k]]+=h
    e=heater.copy()
    for k in range(len(cells)):e[cells[k]]-=H*ma[k]
    for k in range(len(cw)):e[cw[k]]-=H*mf[k]
    outlet=np.zeros(n)
    for k in range(len(oi)):outlet[oi[k]]+=eo[k]
    kk=np.empty(n);new=np.empty(n)
    for k in range(n):
        e[k]=Cp[k]*T[k]+dt*(e[k]-(left[k]-right[k])-outlet[k])
        kk[k]=KC if solid[k] else KL*(1-an[k])+KV*an[k]
        new[k]=area[k]*(8978*381 if solid[k] else (1.-an[k])*(L*CL)+an[k]*(V*CV))
    cond=np.empty_like(length)
    for k in range(len(i)):cond[k]=length[k]/(di[k]/kk[i[k]]+dj[k]/kk[j[k]])
    return e,new,cond
@njit(cache=True,nogil=True)
def update_mom(fl,area,an,U,dt,M,mm,mdot,pp,visc,proj):
    x=np.empty_like(U);err=0.;acc=0.;f0=0.;f1=0.
    for i in range(len(U)):
        a=an[fl[i]];m=(L*(1.-a)+V*a)*area[fl[i]]
        err=max(err,abs((m-M[i]+dt*(mm[i]-mdot[i]))/M[i]))
        for j in range(2):
            t=dt*(pp[i,j]+visc[i,j]);u=M[i]*U[i,j]
            x[i,j]=(u-t)/m+proj[i,j]
            val=m*(x[i,j]-proj[i,j])-u+t
            if j==0:f0+=val
            else:f1+=val
            acc+=abs(u)
    return x,err,max(abs(f0),abs(f1))/max(acc,1e-30)
