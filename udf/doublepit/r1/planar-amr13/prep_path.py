"""Build two independent entry states. Copy only U, V and current volume flux from the same-mesh provisional first step."""
from pathlib import Path
import os,json,hashlib,sys,shutil,re
import h5py,numpy as np
s=Path(__file__).resolve().parent;w=s.parents[1];root=w.parents[1]
s8=s.parent/'stage8';v=w/'validation/stage13';r=w/'runs/stage13';a=root/'04_Analysis/DoubleB6/stage13'
stage=w/'runs/stage13';release=root/'08_Releases/DoubleB6'
sys.path.insert(0,str(s.parent/'stage4'))
from project_seed import mesh_stamp,equal,sets,sha
sys.path.insert(0,str(s8))
from meshread import topo,unpack
from portable_case import clock
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False),'utf8')
def get(p):return json.loads(p.read_bytes())
def name(i):return f'DoubleB6_2D_{i}mm_Long1'
def data(i):
 d=stage/f'pathtrial{i}';heat=stage/f'hot{i}';sub=s/f'Path{i}';lib=f'dp2r{i}'
 spec=get(d/'inputs.json');assert spec['pitch_mm']==i
 sub.mkdir(exist_ok=True)
 for x in ('base','evidence','rebuild'):(sub/x).mkdir(exist_ok=True)
 sig=72041+i*100
 conf=dict(pitch=i,signature=sig,cells=spec['count'],faces=spec['wall_faces'],lib=lib)
 dump(sub/'planar.json',conf)
 receipt=get(d/lib/'build_receipt.json')
 files={}
 for k,h in receipt['source_sha256'].items():files[f'{lib}/src/{k}']=h
 for k,h in receipt['dll_sha256'].items():files[f'{lib}/win64/{k}/libudf.dll']=h
 for k,h in files.items():
  assert sha(d/k)==h
  (sub/k).parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(d/k,sub/k)
 code=s/f'P2_{i}mm'
 assert all(sha(code/'source'/k)==h for k,h in receipt['source_sha256'].items())
 build=(code/'build.py').read_text('utf8').replace('sources=ROOT/"source"',f'sources=ROOT.parent/"{lib}"/"src"')
 (sub/'rebuild/build.py').write_text(build,'utf8');shutil.copyfile(code/'config.json',sub/'rebuild/config.json')
 log=(d/'native.trn').read_text(errors='ignore')
 assert f'R1_P2_{i}mm; STARTED accepted' in log
 segment=log.split('[PM-ACCEPTED-SOURCE] step=101 ')[0].split('Updating solution at time level N...')[-1]
 assert 'solution is converged' in segment and re.search(r'\[PM-ACCEPTED-DT\] step=101 pabs_min_Pa=([0-9.]+)',log)
 cas=d/'seeded.cas.h5';dat=d/'seeded.dat.h5';pr=d/'step101.dat.h5';fn=sub/'base/seeded.dat.h5'
 assert mesh_stamp(cas)==mesh_stamp(d/'step101.cas.h5')
 assert abs(clock(dat)[0]-.1)<1e-13 and clock(dat)[1]==100
 assert clock(pr)[1]==101 and abs(clock(pr)[0]-.100000015625)<1.e-13
 shutil.copyfile(dat,fn);shutil.copyfile(cas,sub/'base/seeded.cas.h5')
 moves={'phase-1/faces/SV_VFLUX':'phase-1/faces/SV_VFLUX'}
 for u in 'UV':
  k='phase-1/cells/SV_'+u;j='phase-1/faces/SV_'+u
  moves[k]=k;moves[k+'_M1']=k;moves[j]=j
 with h5py.File(pr) as f,h5py.File(fn,'r+') as out:
  for k,j in moves.items():
   orig=f['results/1/'+j];dst=out['results/1/'+k];assert set(orig)==set(dst)
   for n,q in orig.items():
    t=dst[n];assert np.max(abs(t[:]))==0 and np.isfinite(q[:]).all()
    t[:]=q[:];equal(q,t)
 with h5py.File(dat) as f,h5py.File(fn) as out:
  x=sets(f['results/1']);y=sets(out['results/1']);assert set(x)==set(y)
  for k,b in x.items():
   if k.rsplit('/',1)[0] not in moves:equal(b,y[k])
 for k in ['base/seeded.cas.h5','base/seeded.dat.h5','planar.json']:files[k]=sha(sub/k)
 dump(sub/'fingerprints.json',files)
 n=conf['cells']
 with h5py.File(cas) as c:
  zones=topo(c['meshes/1/cells/zoneTopology']);liquid=np.ones(n,bool);liquid[zones[125]]=False
 states={};Told=None
 for label,p in [('initial',heat/'initial.dat.h5'),('heated',heat/'heated.dat.h5'),('reset',heat/'reset.dat.h5'),('seeded',fn)]:
  t,b=clock(p)
  with h5py.File(p) as h:
   T=unpack(h['results/1/phase-1/cells/SV_T'],n)
   av=unpack(h['results/1/phase-3/cells/SV_VOF'],n)[liquid]
   assert np.isfinite(T).all() and np.isfinite(av).all()
   if label=='heated':Told=T
   if label=='reset':
    assert np.array_equal(Told[liquid],T[liquid]) and np.max(abs(T[~liquid]-378.15))<1.e-8
   if label!='seeded':assert not av.any()
   states[label]=dict(t=t,step=b,cu_K=[float(T[~liquid].min()),float(T[~liquid].max())],water_or_vapor_K=[float(T[liquid].min()),float(T[liquid].max())],vapor_cells=int((av>0).sum()),hash=sha(p))
 with h5py.File(pr) as f:peak=float(np.max(unpack(f['results/1/phase-1/cells/SV_P'],n)[liquid])+101325)
 out=dict(**conf,states=states,reset_dT_water=0,mesh_stamp=mesh_stamp(cas),motion_fields=moves,donor=sha(pr),original=sha(dat),original_peak_Pa=peak)
 dump(sub/'evidence/initial.json',out);print(conf,peak)
def heat_budget(n):
 from meshread import span
 b=s/f'Path{n}';g=r/f'path{n}';hot=r/f'hot{n}'
 ev=get(b/'evidence/initial.json')
 log=(hot/'thermal.trn').read_text(errors='replace')
 assert len(re.findall('solution is converged',log))>=100
 face=np.load(hot/'wall.npz')['temperature']
 assert face.shape==(100,ev['faces']) and np.isfinite(face).all()
 with h5py.File(hot/'heated.cas.h5') as case:
  m=case['meshes/1'];z=topo(m['cells/zoneTopology']);N=ev['cells'];fs=m['faces']
  nf=max(q.stop for q in topo(fs['zoneTopology']).values())
  x=unpack(m['nodes/coords'],int(max(m['nodes/zoneTopology/maxId'][:])))
  ed=np.zeros((nf,2),int)
  for q in fs['nodes'].values():ed[span(q)]=q['nodes'][:].reshape(-1,2)-1
  a=unpack(fs['c0'],nf,0).astype(int)-1;c=unpack(fs['c1'],nf,0).astype(int)-1
  sel=c>=0;idx=np.r_[a,c[sel]]
  ids=np.vstack((ed,ed[sel]))[np.argsort(idx)].reshape(-1,6)
  ids.sort(axis=1);t=x[ids[:,::2]]
  area=abs(np.linalg.det(t[:,1:]-t[:,:1]))*.5
 assert abs(area.sum()-.00024)<1.e-13
 cu=np.zeros(N,bool);cu[z[125]]=True
 with h5py.File(hot/'heated.dat.h5') as h:T=unpack(h['results/1/phase-1/cells/SV_T'],N)
 removed=float(((T[cu]-378.15)@area[cu])*8978*381)
 liquid=float(((T[~cu]-373.15)@area[~cu])*998.2*4182)
 ev.update(reset_removed_J_m=removed,liquid_gain_J_m=liquid,preheat_input_J_m=100.,imbalance_J_m=removed+liquid-100.,preheat_wall=face.shape)
 print('heat',n,removed,liquid,ev['imbalance_J_m'])
 dump(b/'evidence/initial.json',ev)
if __name__=='__main__':
 for i in sys.argv[1:]:data(int(i));heat_budget(int(i))
