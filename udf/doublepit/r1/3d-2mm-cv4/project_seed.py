"""Isolated CFF commissioning on R1. No predictor clock, temperature, alpha, pressure or UDM transfer."""
from pathlib import Path
import sys,os,hashlib,json,shutil,time
import h5py,numpy as np
import argparse,re
if not __debug__:
 raise RuntimeError("Verification requires enabled assertions.")
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for x in iter(lambda:f.read(1048576),b''):h.update(x)
 return h.hexdigest()
def sets(g):
 data={}
 def take(n,b):
  if isinstance(b,h5py.Dataset):data[n]=b
 g.visititems(take)
 return data
def mesh_stamp(c):
 h=hashlib.sha256()
 with h5py.File(c) as f:
  for g in ['nodes/coords','cells/zoneTopology','faces/c0','faces/c1','faces/nodes']:
   for k,v in sorted(sets(f['meshes/1/'+g]).items()):
    if v.dtype.kind not in 'OSU':h.update(k.encode());h.update(v[:].tobytes())
 return h.hexdigest()
def equal(x,y):
 assert x.shape==y.shape and x.dtype==y.dtype
 for k in ('minId','maxId'):
  if k in x.attrs or k in y.attrs:assert np.array_equal(x.attrs[k],y.attrs[k])
 assert np.array_equal(x[()],y[()],equal_nan=x.dtype.kind in 'fc'),x.name
def apply(d,base,mode,output):
 args=json.loads((d/'inputs.json').read_bytes())
 assert base==d/'predict'
 ref=json.loads((base/'inputs.json').read_bytes())
 assert base.is_dir() and ref['dt']==args['dt']
 assert ref['mode']=='provisional'
 log=(base/'native.trn').read_text(errors='ignore')
 assert log.count('[PM-ACCEPTED-SOURCE] step=101 ')==1
 assert log.count('[PM-ACCEPTED-DT] step=101 ')==1
 assert 'step=102 time_s=' not in log
 assert ref['threads']==4 and ref['dimension']==3
 assert args['threads']==4 and args['mode']=='physical'
 assert args['model']==ref['model']=='D3_2mm'
 assert 'R1_D3_2mm_CV4; STARTED accepted' in log
 assert args['lib']['source_sha256']['model.c']=='8e3451d0aca2e230b5b1e556d274db4f2ddc512fb8ed1cc03d0000cbb9a71bbe'
 dt=float(ref['dt'])
 m=re.search(r'\[PM-ACCEPTED-SOURCE\] step=101 time_s=(\S+) dt_s=(\S+) evap=(\S+) cond=(\S+) film=(\S+)',log)
 assert 0<dt<=1.5e-7 and m and abs(float(m[1])-.1-dt)<1.e-13 and abs(float(m[2])-dt)<1.e-16
 assert float(m[3])>0 and float(m[4])==0 and float(m[5])==0
 q=re.search(r'\[PM-ACCEPTED-DT\] step=101 pabs_min_Pa=(\S+) joint_raw_Co=(\S+)',log)
 assert q and float(q[1])>0 and 0<=float(q[2])<=.9
 seg=log.split('Updating solution at time level N...')[-1]
 it=re.findall(r'(?m)^\s*(\d+)\s+[-+.\d]+[eE][+-]\d+\s+',seg)
 conv=re.findall(r'!\s*(\d+)\s+solution is converged',seg)
 assert it and conv and it[-1]==conv[-1]
 assert '[PM-CV4]' in log
 assert args['lib']==ref['lib'] and args['sha256']==ref['sha256']
 assert args['reset_case']==ref['reset_case'] and args['reset_data']==ref['reset_data']
 assert mesh_stamp(base/'step101.cas.h5')==mesh_stamp(base/'seeded.cas.h5')==mesh_stamp(d/'before.cas.h5')
 assert mode=='UVQ'
 moves={};src=d/'synced.dat.h5';dst=output/'projected.dat.h5'
 output.mkdir(exist_ok=False)
 assert not dst.exists()
 shutil.copyfile(src,dst)
 with h5py.File(base/'step101.dat.h5') as pr,h5py.File(base/'seeded.dat.h5') as sd,h5py.File(dst,'r+') as temp:
  def origin(f):return f['results/1']
  for key in ['phase-1/cells/SV_U','phase-1/cells/SV_V','phase-1/cells/SV_W','phase-1/cells/SV_T','phase-1/cells/SV_P','phase-1/cells/SV_DENSITY','phase-3/cells/SV_VOF','phase-3/cells/SV_VOF_M1']:
   a=origin(sd)[key];b=origin(temp)[key]
   for k in a:equal(a[k],b[k])
  if 'UV' in mode:
   for comp in 'UVW':
    key='phase-1/cells/SV_'+comp
    moves[key]=key;moves[key+'_M1']=key
    key='phase-1/faces/SV_'+comp
    moves[key]=key
  if 'Q' in mode:moves['phase-1/faces/SV_VFLUX']='phase-1/faces/SV_VFLUX'
  for t,f in moves.items():
   target=origin(temp)[t];source=origin(pr)[f]
   assert set(target)==set(source)
   for key in target:
    b=target[key];q=source[key]
    assert np.max(np.abs(b[:]))==0 and np.isfinite(q[:]).all()
    for k in ('minId','maxId'):assert np.array_equal(b.attrs[k],q.attrs[k])
    b[:]=q[:];equal(b,q)
 with h5py.File(src) as f,h5py.File(dst) as g:
  a=sets(f['results/1']);b=sets(g['results/1']);assert set(a)==set(b)
  for k in a:
   if k.rsplit('/',1)[0] not in moves:equal(a[k],b[k])
 stamp=dict(mode=mode,base=base.name,donor=sha(base/'step101.dat.h5'),original=sha(src),projected=sha(dst),keys=moves)
 (output/'transfer.json').write_text(json.dumps(stamp,indent=2))
 print('Checked kinematic transfer only',mode,flush=True)

if __name__=='__main__':
 parser=argparse.ArgumentParser(description="Reproduce a fresh R1 CV4 projection. Never run on a physical restart.")
 parser.add_argument("trial",type=Path)
 parser.add_argument("new_output_directory",type=Path)
 a=parser.parse_args()
 folder=a.trial.resolve()
 apply(folder,folder/'predict','UVQ',a.new_output_directory.resolve())
