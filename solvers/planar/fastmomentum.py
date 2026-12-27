"""Fuse the 2 velocity columns of Jacobi PCG on the existing CSR graph.
No fastmath, parallel reductions, lagged matrix, or change to closure coefficients.
"""
from facefast import FastFaces
import math
import numpy as np
from numba import njit


@njit(cache=True, nogil=True)
def _coeff(a,M,dt,u,v,wc,wk,LF,D1,D2):
    mu=np.empty(len(M));diag=np.zeros(len(M));edge=np.empty(len(u))
    for i in range(len(M)):
        mu[i]=.001003*(1.-a[i])+1.34e-5*a[i]
    for k in range(len(wc)):
        i=wc[k];diag[i]+=wk[k]*mu[i]
    for i in range(len(M)):
        diag[i]=M[i]+dt*diag[i]
    for k in range(len(u)):
        edge[k]=dt*(LF[k]/(D1[k]/mu[u[k]]+D2[k]/mu[v[k]]))
    return diag,edge


@njit(cache=True, nogil=True)
def _solve(ptr,col,data,diag,M,U,dt,adv):
    n=len(M)
    inv=np.empty(n)
    x=np.zeros((n,2));p=np.empty((n,2));r=np.empty((n,2));Ap=np.empty((n,2))
    b=np.empty((n,2))
    norm0=0.;norm1=0.;rz0=0.;rz1=0.
    for i in range(n):
        d=data[diag[i]]
        if not (d>0. and math.isfinite(d)):return x,math.inf,Ap,-1
        inv[i]=1./d
        s=0.;t=0.
        for k in range(ptr[i],ptr[i+1]):
            j=col[k];w=data[k]
            s+=w*U[j,0];t+=w*U[j,1]
        y=-dt*adv[i,0]-(s-M[i]*U[i,0]);z=-dt*adv[i,1]-(t-M[i]*U[i,1])
        b[i,0]=y;b[i,1]=z;r[i,0]=y;r[i,1]=z
        norm0+=y*y;norm1+=z*z
        p[i,0]=y*inv[i];p[i,1]=z*inv[i]
        rz0+=y*p[i,0];rz1+=z*p[i,1]
    if not math.isfinite(norm0+norm1):return x,math.inf,Ap,-2
    working0=norm0>0.;working1=norm1>0.
    it=0
    while working0 or working1:
        if it>=100:return x,math.inf,Ap,-3
        it+=1
        pap0=0.;pap1=0.
        for i in range(n):
            s=0.;t=0.
            for k in range(ptr[i],ptr[i+1]):
                j=col[k];w=data[k]
                s+=w*p[j,0];t+=w*p[j,1]
            Ap[i,0]=s;Ap[i,1]=t
            pap0+=s*p[i,0];pap1+=t*p[i,1]
        if working0 and not (pap0>0. and rz0>0.):return x,math.inf,Ap,-4
        if working1 and not (pap1>0. and rz1>0.):return x,math.inf,Ap,-4
        h0=rz0/pap0 if working0 else 0.
        h1=rz1/pap1 if working1 else 0.
        rr0=0.;rr1=0.;rho0=0.;rho1=0.
        for i in range(n):
            x[i,0]+=h0*p[i,0];x[i,1]+=h1*p[i,1]
            y=r[i,0]-h0*Ap[i,0];z=r[i,1]-h1*Ap[i,1]
            r[i,0]=y;r[i,1]=z
            rr0+=y*y;rr1+=z*z
            rho0+=y*(y*inv[i]);rho1+=z*(z*inv[i])
        working0=working0 and rr0>1.e-22*norm0
        working1=working1 and rr1>1.e-22*norm1
        if not (working0 or working1):break
        t0=rho0/rz0 if working0 else 0.
        t1=rho1/rz1 if working1 else 0.
        for i in range(n):
            p[i,0]=r[i,0]*inv[i]+t0*p[i,0] if working0 else 0.
            p[i,1]=r[i,1]*inv[i]+t1*p[i,1] if working1 else 0.
        rz0=rho0;rz1=rho1
    # Recompute true column residuals and B@(U+x) in exactly the same row order.
    e0=0.;e1=0.
    for i in range(n):
        s=0.;t=0.;a=0.;c=0.
        for k in range(ptr[i],ptr[i+1]):
            j=col[k];w=data[k]
            y=x[j,0];z=x[j,1]
            s+=w*y;t+=w*z
            a+=w*(U[j,0]+y);c+=w*(U[j,1]+z)
        y=s-b[i,0];z=t-b[i,1]
        e0+=y*y;e1+=z*z
        Ap[i,0]=(a-M[i]*(U[i,0]+x[i,0]))/dt
        Ap[i,1]=(c-M[i]*(U[i,1]+x[i,1]))/dt
    err=math.sqrt(e0+e1)/max(math.sqrt(norm0+norm1),1e-30)
    if not math.isfinite(err) or err>2.e-10 or e0>1.e-22*norm0 or e1>1.e-22*norm1:
        return x,err,Ap,-5
    return x,err,Ap,it


class TurboFaces(FastFaces):
    # Instance counters are diagnostics only; no persistent solver history.
    pcg_calls=0
    pcg_fallbacks=0
    pcg_steps=0
    pcg_last=0
    def viscous(self,a,M,U,dt,adv,opt):
        if opt==0 or not hasattr(self.G,'args'):
            return super().viscous(a,M,U,dt,adv,opt)
        diag,edge=_coeff(a,M,dt,self.u,self.v,self.wc,self.wall_k,self.d.LF,self.d.D1,self.d.D2)
        B=self.G.update(diag,edge)
        inc,err,visc,it=_solve(B.indptr,B.indices,B.data,self.G.args[2],M,U,dt,adv)
        self.pcg_calls+=1;self.pcg_last=it
        if it<0:
            self.pcg_fallbacks+=1
            return super().viscous(a,M,U,dt,adv,opt)
        self.pcg_steps+=it
        return inc,err,visc
