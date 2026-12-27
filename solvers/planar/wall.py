"""Independent per-wall film reservoir. No VOF tagging or source clamping."""
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
from pathlib import Path
import hashlib, json
import numpy as np
ROOT=Path(__file__).resolve().parent
TS=373.12429580541163
RL=998.2
RV=.5542
MU=.001003
SIG=.05891
KL=.6
HFG=2256400.
KT=.12196238460574935
RI=1/(KT*HFG)
DRY=1e-9
VERSION="V6"
class Wall:
    keys=("alpha","Tw","state","wet_count","delta","birth","generation","evap","rewet_count",
          "sweeps","dried","deposit","returned","seed_mass","delta0","end_reason","last_sweep",
          "last_speed","last_ca","last_radius","last_reject","last_q","last_m")
    def _values(self,x,name):
        a=np.broadcast_to(np.asarray(x,dtype=float),(self.n,))
        if not np.isfinite(a).all():raise ValueError("Nonfinite "+name)
        return a
    def _inputs(self,alpha,Tw):
        a=self._values(alpha,"alpha");t=self._values(Tw,"Tw")
        if np.any((a<0)|(a>1)|(t<=0)):raise ValueError("Invalid accepted fields")
        return a.copy(),t.copy()
    def seed(self,alpha,Tw,delta=None):
        self.alpha,self.Tw=self._inputs(alpha,Tw)
        self.age=0.;self.step=0
        self.delta=self._values(0 if delta is None else delta,"initial thickness").copy()
        if np.any(self.delta<0):raise ValueError("Negative thickness")
        self.state=np.where(self.delta>DRY,2,np.where(self.alpha<=.10,1,0))
        self.wet_count=np.where(self.alpha<=.10,2,0)
        self.generation=(self.delta>DRY).astype(np.int64)
        self.seed_mass=RL*self.delta*self.A
        self.delta0=self.delta.copy()
        for key in self.keys:
            if key not in ("alpha","Tw","delta","delta0","state","wet_count","generation","seed_mass"):
                setattr(self,key,np.zeros(self.n))
        self.ready=True;self.pending=False
    def plan(self,dt):
        if not self.ready or not (np.isfinite(dt) and dt>0):raise ValueError("Need initial state and positive dt")
        self.dt=float(dt)
        drive=np.maximum(self.Tw-TS,0)
        active=(self.delta>DRY)&(drive>0)
        x=self.delta+KL*RI
        avail=2*KL*dt*drive/(RL*HFG)
        loss=avail/(x+np.sqrt(np.maximum(0.,x*x-avail)))
        raw_next=np.where(active,np.where(avail>=x*x-(DRY+KL*RI)**2,DRY,
                                          np.maximum(DRY,self.delta-loss)),self.delta)
        self.mraw=(self.delta-raw_next)*RL*self.A/(dt*self.V)
        self.m=self.mraw.copy()
        self.q=self.m*HFG*self.V/self.A
        self.trial=np.where(active,np.maximum(DRY,self.delta-self.q*dt/(RL*HFG)),self.delta)
        expiry=RL*HFG*(self.delta-DRY)/np.where(active,drive,1.)*((self.delta+DRY)/(2*KL)+RI)
        self.film_fraction=np.where(active,np.clip(expiry/dt,0.,1.),0.)
        self.mask=self.film_fraction>0
        self.pending=True
        return self.m.copy(),self.q.copy()
    def commit(self,alpha,Tw,gt,Rm,connected):
        if not self.pending:raise RuntimeError("Commit needs one prepared interval")
        a,t=self._inputs(alpha,Tw)
        g=self._values(gt,"gt");rad=self._values(Rm,"Rm")
        c=self._values(connected,"connected")
        if not np.all((c==0)|(c==1)):raise ValueError("Bad connectivity")
        d=self.trial.copy();dt=self.dt; when=self.age+dt
        dry=(self.delta>DRY)&(d<=DRY)
        wet=a<=.10;rewet=wet&(d>DRY)
        self.evap+=RL*self.A*(self.delta-d)
        self.returned[rewet]+=RL*self.A[rewet]*d[rewet]
        self.end_reason[dry]=1;self.end_reason[rewet]=2
        self.dried+=dry;self.rewet_count+=rewet
        d[rewet]=0.
        da=a-self.alpha; sweep=(self.alpha<.5)&(a>=.5)&(da>=1e-4)
        self.sweeps+=sweep
        self.last_sweep[sweep]=self.age+dt*(.5-self.alpha[sweep])/da[sweep]
        j=sweep&(d<=DRY)
        speed=da/(dt*np.maximum(g,1.))
        ca=MU*speed/SIG
        pred=1.34*rad*np.maximum(ca,0.)**(2./3.)
        reject=np.select([self.state!=1,c==0,g<1,(ca<1e-8)|(ca>.01),~self.smooth,
                          (rad<2*self.h)|(rad>.005),pred<=DRY],[1,2,3,4,6,5,7],default=0)
        self.last_reject[j]=reject[j]
        self.last_speed[j]=speed[j]; self.last_ca[j]=ca[j]; self.last_radius[j]=rad[j]
        born=j&(reject==0)
        # Diagnostic accounting of pre-existing cutoff residue on overwritten faces.
        self.returned[born]+=RL*d[born]*self.A[born]
        self.deposit[born]+=RL*pred[born]*self.A[born]
        self.generation+=born
        self.birth[born]=self.last_sweep[born]
        self.end_reason[born]=0
        self.delta0[born]=pred[born];d[born]=pred[born]
        self.wet_count=np.where(wet,np.minimum(2,self.wet_count+1),0)
        eligible=(self.wet_count>=2)|((self.state==1)&(a<.5))
        self.state=np.where(d>DRY,2,np.where(eligible,1,np.where(self.generation>0,3,0)))
        self.delta=d;self.Tw=t;self.alpha=a
        self.last_m=self.m.copy();self.last_q=self.q.copy()
        self.age=when;self.step+=1;self.pending=False
        return born,dry,rewet
    def balance(self):
        return self.seed_mass+self.deposit-self.evap-self.returned-RL*self.A*self.delta

