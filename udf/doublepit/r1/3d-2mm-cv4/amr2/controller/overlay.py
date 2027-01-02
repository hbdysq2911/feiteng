"""Common-refinement comparison of CFF-verified snapshots for a single AMR interval."""
from pathlib import Path
import json,csv
import numpy as np
def fields(d):
 with (Path(d)/'monitor.csv').open(encoding='utf-8-sig') as f:rec=list(csv.DictReader(f))[-1]
 with np.load(Path(d)/'grids'/(rec['grid']+'.npz')) as g:
  x,z,v,level,parent=[g[k] for k in ('x_m','zone','volume','level','parent_id')]
 with np.load(Path(d)/'fields'/('%08d.npz'%int(rec['step']))) as f:
  assert str(f['grid'])==rec['grid'] and abs(float(f['time_s'])-float(rec['time_s']))<1.e-12
  T=f['T_K'];a=f['alpha_v'];assert np.isfinite(T).all() and np.isfinite(a[z!=125]).all()
  a[z==125]=0
 return x,z,v,level,parent,T,a,float(rec['time_s'])
def overlay(one,two):
 A,B=fields(one),fields(two)
 assert abs(A[-1]-B[-1])<1.e-12
 def align(x,y,shift):
  def label(a):
   return np.ascontiguousarray(np.floor(a*1.e10+shift).astype('<i4')).view('V12').ravel()
  l,r=label(x),label(y)
  _,i,j=np.intersect1d(l,r,assume_unique=True,return_indices=True)
  assert len(i)==len(np.unique(i))==len(np.unique(j))
  assert np.all(np.max(np.abs(x[i]-y[j]),axis=1)<1.e-12)
  return i,j
 def groups(F,M,f,m,shift):
  # Isolate complete sibling sets among the unmatched leaves.
  ids=F[4][f]
  keys,count=np.unique(ids,return_counts=True)
  mask=np.isin(ids,keys[(count==8)&(keys>=0)])
  if not mask.any():return np.empty(0,dtype=int),np.empty(0,dtype=int)
  blocks=f[mask][np.argsort(ids[mask])].reshape(-1,8)
  cellv=F[2][blocks]
  c=(F[0][blocks]*cellv[:,:,None]).sum(axis=1)/cellv.sum(axis=1)[:,None]
  i,j=align(c,M[0][m],shift)
  fc=blocks[i];mc=m[j]
  assert np.all(F[1][fc]==M[1][mc,None]) and np.all(F[3][fc]==1+M[3][mc,None])
  assert np.allclose(F[2][fc].sum(axis=1),M[2][mc],rtol=1.e-8,atol=1.e-25)
  assert np.allclose(F[2][fc]*8,M[2][mc,None],rtol=1.e-8,atol=1.e-25)
  return fc.ravel(),mc.repeat(8)
 for shift in (.5,.234567,.88121):
  i,j=align(A[0],B[0],shift)
  assert np.all(A[1][i]==B[1][j]) and np.all(A[3][i]==B[3][j])
  assert np.allclose(A[2][i],B[2][j],rtol=1.e-8,atol=1.e-25)
  f=np.ones(len(A[1]),bool);f[i]=False;g=np.ones(len(B[1]),bool);g[j]=False
  f=np.flatnonzero(f);g=np.flatnonzero(g)
  u,w=groups(A,B,f,g,shift);y,x=groups(B,A,g,f,shift)
  I=np.r_[i,u,x];J=np.r_[j,w,y]
  vol=np.r_[A[2][i],A[2][u],B[2][y]]
  if (np.allclose(np.bincount(I,weights=vol,minlength=len(A[1])),A[2],rtol=1e-8,atol=1.e-25)
      and np.allclose(np.bincount(J,weights=vol,minlength=len(B[1])),B[2],rtol=1e-8,atol=1.e-25)):break
 else:raise ValueError('Not a fully covered one-generation AMR overlay')
 va=A[6][I];vb=B[6][J];ta=A[5][I];tb=B[5][J]
 mass=float(vol@va)
 assert abs(mass-A[2]@A[6])<1.e-21 and abs(vol@vb-B[2]@B[6])<1.e-21
 d=np.abs(va-vb);t=np.abs(ta-tb)
 fluid=A[1][I]!=125
 return dict(ref_cells=len(A[1]),new_cells=len(B[1]),pieces=len(I),exact_pairs=len(i),
         fine_ref=len(u)//8,fine_new=len(y)//8,alpha_v_L1_pct=100*float(vol@d)/mass,alpha_v_linf=float(d.max()),
         temperature_fluid_linf_K=float(t[fluid].max()),temperature_copper_linf_K=float(t[~fluid].max()),
         temperature_l1_K=float(vol@t/vol.sum()),peak_alpha_xyz_mm=(A[0][I[d.argmax()]]*1000).tolist())
if __name__=='__main__':
 import sys
 if len(sys.argv)!=3:raise SystemExit('usage: python -B overlay.py REF_DIR CANDIDATE_DIR')
 print(json.dumps(overlay(*sys.argv[1:]),allow_nan=False,indent=2))
