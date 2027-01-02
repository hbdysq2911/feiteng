"""CFF diagnostics for one-level 1-to-4 triangle adaptation. No solution edits."""
from meshread import np,h5py,span,unpack,topo
from records import walls
from engine import require,pair,clock,nc,nw,signature
def read(base,solution=False):
 cas,dat=pair(base)
 with h5py.File(cas) as f:
  m=f['meshes/1'];c=m['cells'];fs=m['faces']
  fz=topo(fs['zoneTopology']);cz=topo(c['zoneTopology'])
  N=max(v.stop for v in cz.values());nf=max(v.stop for v in fz.values())
  z=np.zeros(N,'i4')
  for k in (125,179,152,206):z[cz[k]]=k
  live=z!=0;parent=np.full(N,-1,'i4')
  if 'tree' in c:
   for b in c['tree'].values():
    counts=b['nkids'][:];ii=np.arange(N,dtype='i4')[span(b)]
    require(np.all((counts==4)|(counts==0)),'non-quartet hierarchy')
    live[ii[counts>0]]=False
    parent[b['kids'][:].astype('i4')-1]=np.repeat(ii,counts.astype('i4'))
  active=np.flatnonzero(live).astype('i4')
  n=len(active);ci=np.full(N,-1,'i4');ci[active]=np.arange(n)
  par=parent[active];require(n==nc+3*int(np.sum(par>=0)//4),'unexpected tree shape')
  xyz=unpack(m['nodes/coords'],int(max(m['nodes/zoneTopology/maxId'][:])))
  ids=np.full((nf,2),-1,'i4')
  for b in fs['nodes'].values():
   require((b['nnodes'][:]==2).all(),'2D segment faces required')
   ids[span(b)]=b['nodes'][:].reshape(-1,2)-1
  c0=unpack(fs['c0'],nf,0).astype('i4')-1;c1=unpack(fs['c1'],nf,0).astype('i4')-1
  use=(c0>=0)&live[c0]&((c1<0)|live[c1])&(ids[:,0]>=0)
  for i,t in zip(fs['zoneTopology/id'][:],fs['zoneTopology/zoneType'][:]):
   if t==31:use[fz[i]]=False
  wi=np.concatenate([np.arange(fz[k].start,fz[k].stop) for k in (35,38,39)])
  wall=xyz[ids[wi]]
  wa=np.linalg.norm(wall[:,1]-wall[:,0],axis=1)
  wz=np.concatenate([np.full(fz[k].stop-fz[k].start,k) for k in (35,38,39)])
  require(len(wi)==nw and (wa>0).all() and use[wi].all(),'wall topology changed')
  owner=ci[c0[wi]];z=z[active]
  require((z[owner]!=125).all(),'expected fluid-side film patches')
  left=ci[c0[use]];right=np.where(c1[use]>=0,ci[c1[use]],-1)
  ok=(right>=0)&(z[left]!=125)&(z[right]!=125);edges=np.asarray([left[ok],right[ok]])
  # Original vertices recovered by discarding collinear edge-midpoints.
  two=right>=0;cell=np.r_[left,right[two]]
  face=np.r_[np.arange(len(left),dtype='i4'),np.flatnonzero(two).astype('i4')]
  count=np.bincount(cell,minlength=n)
  require(count.min()>=3 and count.max()<=6,'invalid active segment count')
  by=face[np.argsort(cell,kind='stable')];begin=count.cumsum()-count
  iv=np.empty((n,3),dtype='i4');ids=ids[use]
  for k in np.unique(count):
   ii=np.flatnonzero(count==k);verts=ids[by[begin[ii,None]+np.arange(k)]].reshape(len(ii),-1)
   if k==3:
    verts.sort(1);require(np.array_equal(verts,np.repeat(verts[:,::2],2,axis=1)),'not triangular')
    iv[ii]=verts[:,::2];continue
   q=xyz[verts];jj=np.arange(len(ii))
   first=((q-q.mean(1,keepdims=True))**2).sum(2).argmax(1)
   diff=q-q[jj,first,None,:];second=(diff**2).sum(2).argmax(1)
   dr=diff[jj,second];third=np.abs(diff[:,:,0]*dr[:,None,1]-diff[:,:,1]*dr[:,None,0]).argmax(1)
   iv[ii]=verts[jj[:,None],np.stack([first,second,third],1)]
   tri=xyz[iv[ii]];bary=diff@np.linalg.inv(tri[:,1:]-tri[:,:1])
   require(bary.min()>-1.e-7 and bary.sum(2).max()<1.0000001,'non-triangular cell')
  tri=xyz[iv];X=tri.mean(1);V=abs(np.linalg.det(tri[:,1:]-tri[:,:1]))/2
  require((V>0).all() and abs(V.sum()-2.4e-4)<1e-13,'area mismatch')
 with h5py.File(dat) as f:
  res=f['results/1']
  def field(name):return unpack(res[name],N)[active]
  T=field('phase-1/cells/SV_T');A=field('phase-3/cells/SV_VOF');B=field('phase-3/cells/SV_VOF_M1')
  A[z==125]=0;B[z==125]=0
  fluid={}
  if solution:
   for nm in ['U','V','P']:
    fld=field('phase-1/cells/SV_'+nm);fld[z==125]=0.
    require(np.isfinite(fld).all(),'nonfinite '+nm)
    fluid['flow_'+nm]=fld
  t,k=clock(dat);W=walls(f,wi)
  require(all(np.isfinite(x).all() for x in (A,B,T,W)),'nonfinite state')
  require((W[:,11]==signature).all() and (W[:,28]==k).all() and abs(W[:,4]-t).max()<1.e-12,'invalid wall history')
 return dict(X=X,V=V,edges=edges,zone=z,owner=owner,wall_zone=wz,wall_X=wall.mean(axis=1),length=wa,W=W,T=T,A=A,B=B,par=par,t=t,step=k,active=active,N=N,**fluid)
def totals(g):
 W=g['W'];L=g['length'];z=g['zone'];V=g['V'];f=z!=125
 return dict(cells=len(z),vap_m2=float(V@g['A']),prev_vap_m2=float(V@g['B']),
   Cu_K=float(np.average(g['T'][~f],weights=V[~f])),fluid_K=float(np.average(g['T'][f],weights=V[f])),
   film_kg_m=float(L@(W[:,0]*W[:,22])),covered_m=float(L[W[:,0]>0].sum()),delta_max_m=float(W[:,0].max()),
   cum_evap_kg_m=float(W[:,12].sum()),step=g['step'],time=g['t'])
def compare(a,b,evolved=False):
 require(a['step']==b['step'] and abs(a['t']-b['t'])<1.e-13,'AMR clock changed')
 orders=[]
 for g in (a,b):orders.append(np.lexsort((g['wall_X'][:,1],g['wall_X'][:,0],g['wall_zone'])))
 u,v=orders
 require(abs(a['wall_X'][u]-b['wall_X'][v]).max()<1.e-12 and np.array_equal(a['wall_zone'][u],b['wall_zone'][v]),'wall moved')
 dw=np.max(abs(a['W'][u]-b['W'][v]),axis=0)
 if not evolved:require(np.array_equal(a['W'][u],b['W'][v]),'film history changed')
 def key(x,shift):return np.ascontiguousarray(np.floor(x*1e10+shift).astype('<i4')).view('V8').ravel()
 X=a['X'];Y=b['X'];cc,rem=divmod(len(Y)-len(X),3)
 require(cc>=0 and not rem,'unexpected leaf count')
 # Single-level triangle refinement retains one centroid at the original centre.
 keep=b['par']<0
 req=len(X)-cc
 require(keep.sum()==req,'unexpected change set')
 for shift in (.5,.241,.898):
  _,old,fine=np.intersect1d(key(X,shift),key(Y[keep],shift),assume_unique=True,return_indices=True)
  if len(old)==req:break
 require(len(old)==req,'unmatched unchanged cells')
 fine=np.flatnonzero(keep)[fine]
 require(np.max(abs(X[old]-Y[fine]))<1e-12 and np.array_equal(a['zone'][old],b['zone'][fine]),'unchanged cell position')
 left=np.ones(len(X),bool);left[old]=False
 require(not left[a['owner']].any() and np.all(a['zone'][left]==206),'unexpected zone or wall')
 diffs={k:float(abs(a[k][old]-b[k][fine]).max()) for k in ('A','B','T')}
 if cc:
  kids=np.flatnonzero(~keep);par=b['par'][kids]
  require(np.all(np.unique(par,return_counts=True)[1]==4),'incomplete family')
  groups=kids[np.argsort(par)].reshape(-1,4)
  w=b['V'][groups];V=w.sum(1);w=w/V[:,None]
  center=(Y[groups]*w[:,:,None]).sum(1)
  for shift in (.5,.241,.898):
   _,ii,jj=np.intersect1d(key(X[left],shift),key(center,shift),assume_unique=True,return_indices=True)
   if len(ii)==cc:break
  require(len(ii)==cc,'family centroids')
  ii=np.flatnonzero(left)[ii]
  require(np.max(abs(X[ii]-center[jj]))<1.e-12 and np.allclose(a['V'][ii],V[jj],rtol=1e-9,atol=1e-21),'family area or centroid')
  for k in ('A','B'):
   require(not a[k][ii].any() and not b[k][kids].any(),'phase split')
  diffs['parent_T']=float(np.max(abs(a['T'][ii]-(w*b['T'][groups]).sum(1)[jj])))
  diffs['child_T']=float(np.max(abs(a['T'][ii,None]-b['T'][groups[jj]])))
  diffs['min_height_m']=float(X[ii,1].min())
 if evolved:
  for k in ('T','A','B','flow_U','flow_V','flow_P'):
   proj=np.empty_like(a[k]);proj[old]=b[k][fine]
   if cc:proj[ii]=(w*b[k][groups]).sum(1)[jj]
   err=abs(proj-a[k])
   diffs[k+'_max']=float(err.max());diffs[k+'_rms']=float(np.sqrt(np.average(err**2,weights=a['V'])))
  for j in [35,38,39]:
   mask=a['wall_zone'][u]==j
   diffs[f'wall{j}_K']=float(np.average(a['W'][u,16][mask]-b['W'][v,16][mask],weights=a['length'][u][mask]))
 out=dict(before=totals(a),after=totals(b),changed=cc,history_absmax=float(dw.max()),wall_20_48_absmax=dw.tolist(),diffs=diffs)
 if not evolved:out['pass_state']=bool(diffs['A']<1e-11 and diffs['B']<1e-11 and max(diffs['T'],diffs.get('parent_T',0))<1.e-6)
 return out
