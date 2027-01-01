"""Read after native paired write. VOF and T are sampled in exact z=0 tetrahedron cuts."""
import sys,os,csv,io,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from engine import read,emit,sha,clock,pair,require
from meshread import topo,unpack,span,h5py,np
from PIL import Image,ImageDraw,ImageFont
def npz(p,**fields):
 temp=p.with_suffix('.writing')
 with temp.open('wb') as f:np.savez_compressed(f,**fields)
 os.replace(temp,p)
def geometry(case):
 with h5py.File(case) as f:
  m=f['meshes/1'];c=m['cells'];fs=m['faces']
  require('tree' not in c,'Use static R1 grid only')
  fz=topo(fs['zoneTopology']);cz=topo(c['zoneTopology'])
  n=max(v.stop for v in cz.values());nf=max(v.stop for v in fz.values())
  require(n==341071 and set(cz)=={125,179,152,206},'wrong grid')
  z=np.zeros(n,np.int32)
  for k,sl in cz.items():z[sl]=k
  xyz=unpack(m['nodes/coords'],int(max(m['nodes/zoneTopology/maxId'][:])))
  ids=np.full((nf,3),-1,np.int32)
  for b in fs['nodes'].values():
   require((b['nnodes'][:]==3).all(),'not tetrahedral')
   ids[span(b)]=b['nodes'][:].reshape(-1,3)-1
  c0=unpack(fs['c0'],nf,0).astype(np.int32)-1;c1=unpack(fs['c1'],nf,0).astype(np.int32)-1
  valid=c1>=0
  cc=np.r_[c0,c1[valid]]
  require((np.bincount(cc)==4).all(),'invalid tet')
  vv=np.vstack([ids,ids[valid]])[np.argsort(cc)].reshape(-1,12)
  vv.sort(axis=1);iv=vv[:,::3].copy()
  require((np.repeat(iv,3,axis=1)==vv).all(),'connectivity')
  del vv,cc
  wi=np.concatenate([np.arange(fz[k].start,fz[k].stop) for k in (35,38,39)])
  wall=xyz[ids[wi]]
  wa=.5*np.linalg.norm(np.cross(wall[:,1]-wall[:,0],wall[:,2]-wall[:,0]),axis=1)
  wz=np.concatenate([np.full(fz[k].stop-fz[k].start,k) for k in (35,38,39)])
  require(len(wi)==30484 and (wa>0).all(),'wall')
  wxyz=wall.mean(axis=1)
  xyz4=xyz[iv]
  vol=abs(np.linalg.det(xyz4[:,1:]-xyz4[:,:1]))/6
  require((vol>0).all() and abs(vol.sum()-2.4e-6)<1.e-13,'volume')
  centers=xyz4.mean(axis=1)
  sl=(xyz4[:,:,2].min(axis=1)<=0)&(xyz4[:,:,2].max(axis=1)>=0)
  pix=Image.new('I',(840,504),-1);dr=ImageDraw.Draw(pix)
  for idx in np.flatnonzero(sl):
   tet=xyz4[idx]*1000;points=[]
   for a in range(4):
    p=tet[a]
    if p[2]==0:points.append(p[:2])
    for b in range(a):
     q=tet[b]
     if p[2]*q[2]<0:points.append((p+(q-p)*(p[2]/(p[2]-q[2])))[:2])
   if len(points)<3:continue
   A=np.asarray(points);d=A-A.mean(axis=0);o=np.argsort(np.arctan2(d[:,1],d[:,0]))
   dr.polygon([(int(round(420+150*x)),int(round(324-150*y))) for x,y in A[o]],fill=int(idx))
  raster=np.asarray(pix).copy()
  require((raster>=0).all(),'incomplete cross section')
  return dict(zone=z,x_m=centers,volume=vol,wall_id=wi,wall_zone=wz,wall_xyz_m=wxyz,area_m2=wa,raster=raster)
def walls(f,wi):
 w=np.full((len(wi),29),np.nan)
 for b in f['results/1/phase-1/faces/SV_UDM_I'].values():
  s=span(b);ids=(wi>=s.start)&(wi<s.stop)
  if not ids.any():continue
  lo=wi[ids].min();hi=wi[ids].max()
  w[ids]=b[lo-s.start:hi+1-s.start,20:49][wi[ids]-lo]
 return w
def frame(path,g,T,av,row):
 grid=g['raster'];cz=g['zone'][grid];a=np.nan_to_num(av[grid])
 col=np.array([[22,50,112],[25,135,187],[39,198,173],[251,218,83],[234,107,38],[173,24,42]])
 def cm(x):
  u=np.arange(6)/5.
  return np.stack([np.interp(x,u,y) for y in col.T],axis=2).astype('uint8')
 def rgb():
  v=cm(a);v[cz==125]=[167,130,90];return v
 img=Image.new('RGB',(1730,638),'#F7F9FC')
 img.paste(Image.fromarray(rgb()),(15,72));img.paste(Image.fromarray(cm((T[grid]-373.15)/5)),(875,72))
 d=ImageDraw.Draw(img)
 try:font=ImageFont.truetype('segoeui.ttf',22);bold=ImageFont.truetype('segoeuib.ttf',24)
 except OSError:font=bold=ImageFont.load_default()
 for x,title,spanlabel in [(15,'Vapor volume fraction   |   Cu shown in brown','0.0                              1.0'),(875,'Temperature   |   K','373.15                    378.15')]:
  d.text((x,18),title,font=bold,fill='#153659')
  img.paste(Image.fromarray(cm(np.linspace(0,1,256)[None,:])).resize((256,8)),(x+561,19))
  d.text((x+562,29),spanlabel,font=font,fill='#153659')
 d.text((16,590),'R1     z = 0 mm     |     x = -2.8 ... 2.8 mm     |     y = -1.2 ... 2.16 mm     |     Step %d     |     Age %.6f us     |     dt %.4f ns     |     p_min %.2f kPa'%(row['step'],row['age_ms']*1000,row['dt_s']*1e9,row['pabs_min_Pa']/1.e3),font=font,fill='#173656')
 # Display colour range only. No numerical clipping in stored arrays.
 temp=path.with_suffix('.writing')
 img.save(temp,format='PNG',compress_level=3);os.replace(temp,path)
def dirs(d):
 for x in ('wall','fields','frames','stats','checkpoints','rolling','sessions','grids'):(d/x).mkdir(exist_ok=True,parents=True)
class Records:
 def __init__(self,d,case,prefix):
  self.d=d;dirs(d);self.g=g=geometry(case);self.grid=prefix
  npz(d/'grids'/(prefix+'.npz'),**g)
 def collect(self,base,row,extra=False):
  row=dict(row);step=row['step'];n=step-100;key=f'{step:08d}';start=time.perf_counter()
  d=self.d;g=self.g;z=g['zone'];v=g['volume'];L=z!=125;N=len(z);cas,data=pair(base)
  t,i=clock(data);require(abs(t-row['time_s'])<1e-12 and i==step,'pair clock mismatch')
  with h5py.File(data) as f:
   r=f['results/1'];m=r['phase-1/cells']
   T=unpack(m['SV_T'],N);a=unpack(r['phase-3/cells/SV_VOF'],N)
   p=101325+unpack(m['SV_P'],N)[L]
   speed=np.sqrt(sum(unpack(m['SV_'+k],N)[L]**2 for k in 'UVW'))
   w=walls(f,g['wall_id'])
  require(np.isfinite(w).all() and (w[:,11]==73224).all() and (w[:,-1]==step).all() and abs(w[:,4]-t).max()<1e-12,'wall history')
  require(np.isfinite(T).all() and np.isfinite(a[L]).all() and np.min(p)>0 and np.isfinite(speed).all(),'invalid flow')
  ar=g['area_m2'];wz=g['wall_zone']
  row.update(grid=self.grid,vapor_m3=float(v[L]@a[L]),pit_outside_m3=float(v[z==206]@a[z==206]),pmax_Pa=float(np.max(p)),umax_m_s=float(np.max(speed)),fluid_Tmin_K=float(T[L].min()),fluid_Tmax_K=float(T[L].max()),Cu_Tmin_K=float(T[~L].min()),Cu_Tmax_K=float(T[~L].max()),delta_max_m=float(w[:,0].max()),film_kg=float(ar@(w[:,0]*w[:,22])),covered_area_m2=float(ar[w[:,0]>0].sum()),film_evap_cum_kg=float(w[:,12].sum()),Qfilm_W=float(ar@w[:,15]),active_faces=int((w[:,0]>0).sum()))
  for k in (35,38,39):
   ii=wz==k;row['Tw'+str(k)+'_K']=float(np.average(w[ii,16],weights=ar[ii]))
  # Lossless per-variable ordering saves space for constant tags and wall histories.
  npz(d/'wall'/(key+'.npz'),step=step,time_s=t,grid=self.grid,udm20_48=w.T.copy())
  if n%100==0 or n==1 or extra:npz(d/'fields'/(key+'.npz'),step=step,time_s=t,grid=self.grid,T_K=T,alpha_v=a)
  if n%10==0 or n==1 or extra:frame(d/'frames'/(key+'.png'),g,T,a,row)
  row['record_s']=time.perf_counter()-start
  return row
def csvfile(d,rows):
 if not rows:return
 dest=d/'monitor.csv';tmp=d/'monitor.cache'
 with tmp.open('w',encoding='utf-8-sig',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
 os.replace(tmp,dest)
