from model import *
import numpy as np,h5py,re,csv,statistics
def directory(n,job):
 if job=='fast':return prior/(job+str(n))
 return r/(job+str(n))
def meta(n,job,start=100,stop=104):
 d=directory(n,job);b=s/f'J{n}' if job.startswith('j') else prev/f'P{n}'
 key=get(d/'current.json');assert key['step']>=stop
 step=d/'checkpoints'/f'step{stop:08d}'
 rows=[get(d/'stats'/f'{k:08d}.json') for k in range(start+1,stop+1)]
 assert all(i['step']==start+1+k and i['pabs_min_Pa']>0 and i['raw_evap']==i['evap'] and i['raw_cond']==i['cond'] and not i['retries'] for k,i in enumerate(rows))
 hist=[json.loads(x) for x in rd(d/'events.jsonl').splitlines() if x.strip()]
 wins=[e for e in hist if e['event']=='window' and e['begin']==start and e['end']==stop]
 assert len(wins)==1,wins
 ss=d/'sessions'/rows[0]['session'];txt=(ss/'native.trn').read_text(errors='replace')
 # Fluent prints a repeated starting iteration at each step. Count only accepted increments.
 pattern=re.compile(r'(?m)^\s*(\d+)\s+('+r')\s+('.join([r'[-+0-9.]+[Ee][-+0-9]+']*4)+r')\s+')
 last={int(m.group(1)):list(map(float,m.groups()[1:])) for m in pattern.finditer(txt)}
 ids=[int(x) for x in re.findall(r'!\s*(\d+) solution is converged',txt)]
 resid=np.array([last[k] for k in ids[-len(rows):]])
 assert len(resid)==len(rows)
 assert np.array_equal(resid[:,0],[q['continuity'] for q in rows])
 ctrl=get(ss/'effective.json')
 assert ctrl['nodes']==2
 base=get(next((prior/f'fast{n}').glob('sessions/s100*/effective.json')))
 assert ctrl['methods']==base['methods'] and ctrl['controls']==base['controls']
 for ext in ['cas','dat']:
  assert sha(d/'checkpoints'/f'input.{ext}.h5')==sha(b/'base'/f'seeded.{ext}.h5')
 for k,h in get(b/'fingerprints.json').items():
  if k.startswith('dp2r'):assert sha(ss/k)==h
 cfg=get(ss/'test.json') if (ss/'test.json').exists() else dict(current=[.35,.6,.7],res=[1e-5,1e-3,1e-3,1e-13])
 elapsed=wins[0]['elapsed_s']; nr=len(rows)
 def mean(k):return statistics.mean(t[k] for t in rows)
 dt=[i['dt_s'] for i in rows]
 return dict(label=job,n=n,relax=cfg['current'],criterion=cfg['res'],wall=elapsed,seconds=elapsed/nr,solve=mean('solve_s'),cycle=mean('cycle_s'),write=mean('snapshot_s'),iterations=[q['iterations'] for q in rows],meanIt=mean('iterations'),dt=dt,ms=sum(dt)*1e3,final_residuals=resid.tolist(),co_max=max(q['joint_raw_Co'] for q in rows),min_abs_Pa=min(q['pabs_min_Pa'] for q in rows),max_abs_Pa=max(q['pmax_Pa'] for q in rows),peak_active=max(q['active_faces'] for q in rows),retries=sum(q['retries'] for q in rows))
def err(x,y):
 x=np.array(x); y=np.array(y);z=np.abs(x-y);assert np.isfinite(z).all()
 return dict(inf=float(z.max()),rms=float(np.sqrt(np.mean(z*z))),scale=float(np.max(abs(y))),rel2=float(np.linalg.norm(z)/np.linalg.norm(y)) if np.any(y) else None)
def diff(n,job,other,start=100,stop=104):
 l=directory(n,job);d=directory(n,other)
 out={'test':job,'reference':other}
 def data(b):
  rows=[get(b/'stats'/f'{i:08d}.json') for i in range(start+1,stop+1)]
  def col(k):return [q[k] for q in rows]
  return {k:col(k) for k in rows[0] if k not in ('grid','session','iterations','archive','retries','cycle_s','record_s','snapshot_s','controller_s','solve_s')}
 p=data(l);q=data(d)
 assert p['time_s']==q['time_s'] and p['dt_s']==q['dt_s']
 out['track']={k:err(p[k],q[k]) for k in p}
 def end(b):return h5py.File(b/'checkpoints'/f'step{stop:08d}.dat.h5')
 with end(l) as f,end(d) as h:
  cells={}
  for nm in ('SV_T','SV_U','SV_V','SV_P','SV_VOF'):
   k='results/1/phase-'+('3' if nm=='SV_VOF' else '1')+'/cells/'+nm
   x,y=f[k],h[k]
   assert list(x)==list(y)
   for b in x:assert x[b].shape==y[b].shape and np.array_equal(x[b].attrs['minId'],y[b].attrs['minId'])
   a=np.concatenate([x[b][:] for b in x]);c=np.concatenate([y[b][:] for b in y])
   cells[nm]=err(a,c)
   if nm=='SV_VOF':cells['phase_bin_changes']=int(np.count_nonzero((a>=.5)!=(c>=.5)))
  # Read all UDM records in chunks. Check actual raw vs applied sources on every cell.
  ud='results/1/phase-1/cells/SV_UDM_I'
  peaks=np.zeros(72);sizes=np.zeros(72)
  for b in f[ud]:
   g=f[ud][b];gg=h[ud][b]
   for j in range(0,len(g),4096):
    a=g[j:j+4096];c=gg[j:j+4096]
    for u in (a,c):
     assert np.all(u[:,26]==u[:,27]) and np.all(u[:,28]==u[:,29])
    peaks=np.maximum(peaks,np.max(np.abs(a-c),axis=0));sizes=np.maximum(sizes,np.max(abs(c),axis=0))
  out['udm_inf']=peaks.tolist();out['udm_refscale']=sizes.tolist()
  out['cell']=cells
 w=np.zeros(29)
 for i in range(start+1,stop+1):
  with np.load(l/'wall'/f'{i:08d}.npz') as f,np.load(d/'wall'/f'{i:08d}.npz') as h:
   u=f['udm20_48'];y=h['udm20_48'];assert np.isfinite(u).all() and (u[-1]==i).all()
   w=np.maximum(w,np.max(np.abs(u-y),axis=1))
 out['wall_inf']=w.tolist()
 out['max_Tw_K']=max(out['track'][f'Tw{k}_K']['inf'] for k in (35,38,39))
 return out
def run(n,job,other='fast'):
 x=meta(n,job);ref=meta(n,other);e=diff(n,job,other)
 x.update(speed=ref['wall']/x['wall'],solve_speed=ref['solve']/x['solve'])
 print(job,n,other,'sec',round(x['seconds'],3),'it',x['iterations'],'ratio',round(x['speed'],3),'maxDiff', {k:round(j['inf'],12) for k,j in e['cell'].items() if isinstance(j,dict)},'wall',e['max_Tw_K'],'evap',e['track']['evap']['rel2'],'vof bins',e['cell']['phase_bin_changes'])
 put(v/f'{job}{n}_vs_{other}.json',json.dumps(dict(timing=x,baseline=ref,delta=e),indent=2,allow_nan=False))
if __name__=='__main__':run(int(sys.argv[1]),*sys.argv[2:])
