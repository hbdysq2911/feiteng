"""Geometric AMR policy. SI input, mm internal distances. Pure liquid only. No changes to the phase equations."""
import numpy as np

def marks(g,pitch):
 x,y=(g['X']*1000).T
 i,j=g['edges'];owner=g['owner'];pool=g['zone']==206
 gas=(g['A']!=0)|(g['B']!=0)
 protect=gas.copy();protect[owner]=True
 for k in range(4):
  m=protect.copy();protect[i[m[j]]]=True;protect[j[m[i]]]=True
 target=pool&(y>.94)
 want,hold=envelope(x,y,x[gas],y[gas],pitch)
 safe=target&~protect
 par=g['par'];kids=np.flatnonzero(par>=0)
 mark=np.zeros(len(x),np.int8)
 mark[safe&want&(par<0)]=1
 if len(kids):
  fam=kids[np.argsort(par[kids])].reshape(-1,4)
  assert np.all(par[fam]==par[fam[:,0],None])
  mark[fam[(safe&~hold)[fam].all(axis=1)]]=3
 assert not np.any(mark[protect]) and not np.any(mark[~pool])
 # A contact with the coarse region means the guard was too late. Never adapt the mixed cell itself.
 late=protect&pool&(y>.94)&(par<0)
 return mark,dict(refine=int((mark==1).sum()),coarsen=int((mark==3).sum()),late=int(late.sum()),
                  guarded=int(protect.sum()),gas_cells=int(gas.sum()),gas_top_mm=float(y[gas].max()) if gas.any() else None,
                  protected_target=int((target&want).sum()),active_fine=int(len(kids)))

def reduce_tree(g):
 """Conservative restriction only for diagnostics on either side of a switch."""
 p=g['par'];q=np.flatnonzero(p>=0);b=np.flatnonzero(p<0)
 fam=q[np.argsort(p[q])].reshape(-1,4)
 assert np.all(p[fam]==p[fam[:,0],None])
 vol=g['V'][fam];v=vol.sum(1);w=vol/v[:,None]
 d=dict(V=np.r_[g['V'][b],v],X=np.vstack((g['X'][b],(g['X'][fam]*w[:,:,None]).sum(1))))
 for k in ['A','B','T','flow_P','flow_U','flow_V']:
  d[k]=np.r_[g[k][b],(g[k][fam]*w).sum(1)]
 return d

def audit_switch(g,h):
 assert g['step']==h['step'] and abs(g['t']-h['t'])<1.e-13
 a,b=map(reduce_tree,(g,h))
 def order(t):
  return np.lexsort((t['wall_X'][:,1],t['wall_X'][:,0],t['wall_zone']))
 u,v=map(order,(g,h))
 assert np.array_equal(g['wall_X'][u],h['wall_X'][v]) and np.array_equal(g['wall_zone'][u],h['wall_zone'][v])
 dw=float(abs(g['W'][u]-h['W'][v]).max())
 assert len(a['V'])==len(b['V'])
 for shift in (.5,.25,.875):
  def key(x):return np.ascontiguousarray(np.floor(x*1.e10+shift).astype('<i4')).view('V8').ravel()
  _,i,j=np.intersect1d(key(a['X']),key(b['X']),return_indices=True)
  if len(i)==len(a['V']):break
 assert len(i)==len(a['V']) and abs(a['X'][i]-b['X'][j]).max()<1.e-12
 np.testing.assert_allclose(a['V'][i],b['V'][j],rtol=1.e-9,atol=1.e-20)
 diff={k:float(abs(a[k][i]-b[k][j]).max()) for k in ('A','B','T','flow_P','flow_U','flow_V')}
 return dict(history_max=dw,projected_max=diff,pass_state=(dw==0. and max(diff['A'],diff['B'])<1e-11 and diff['T']<1.e-6))

def envelope(x,y,xx,yy,pitch):
 # Horizontal convex envelope in 0.2 mm strips includes thinning liquid bridges.
 # Include pit mouths even after lift-off, but separated vertical bubbles need not fill the entire column.
 want=np.zeros(len(y),bool);hold=want.copy()
 layers=np.floor(yy/.2).astype(int)
 boxes=[(-pitch/2,pitch/2,0.,0.)]
 for b in np.unique(layers):
  ii=layers==b
  # Outward snapping of mesh boxes, never of VOF or temperature.
  boxes.append((np.floor(xx[ii].min()*5)/5,np.ceil(xx[ii].max()*5)/5,b*.2,(b+1)*.2))
 for lo,hi,low,high in boxes:
  want|=(x>=lo-1.1)&(x<=hi+1.1)&(y>=low-.8)&(y<=high+2.35)
  hold|=(x>=lo-1.55)&(x<=hi+1.55)&(y>=low-1.25)&(y<=high+2.85)
 return want,hold
