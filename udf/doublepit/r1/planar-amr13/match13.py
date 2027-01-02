"""Co-located lower cell, wall and integral comparison; no interpolation of VOF."""
import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from model import *
n=int(sys.argv[1])
if '--isolated' in sys.argv:r=r/'isolated';v=v/'isolated'
old=s.parent/'stage12'/('I2' if n==2 else 'D3')
sys.path[:0]=[str(old),str(s.parent/'stage12/amr')]
import leaf2 as leaf
import numpy as np, csv
import engine as L
def load(q,orig=False):
 p=get((old if orig else s/f'Path{n}')/'planar.json')
 leaf.nc=p['cells'];leaf.signature=p['signature']
 return leaf.read(q,True)
def summary(g):
 k=g['zone']==206;f=g['zone']!=125;w=g['W'];a=g['length']
 return dict(**leaf.totals(g),pool_m2=float(g['V'][k]@g['A'][k]),pressure_max_Pa=float(g['flow_P'][f].max()+101325),
             pressure_min_Pa=float(g['flow_P'][f].min()+101325),qfilm_W_m=float(w[:,15]@a),
             wall_K=[float(np.average(w[:,16][g['wall_zone']==k],weights=a[g['wall_zone']==k])) for k in (35,38,39)])
def match(g,h):
 assert g['step']==h['step'] and abs(g['t']-h['t'])<1.e-13
 def key(u):return np.ascontiguousarray(np.rint(u*1e10).astype('<i4')).view('V8').ravel()
 _,ii,jj=np.intersect1d(key(g['X']),key(h['X']),return_indices=True)
 keep=(abs(g['V'][ii]-h['V'][jj])<1e-19)&(g['zone'][ii]==h['zone'][jj])
 i,j=ii[keep],jj[keep];assert abs(g['X'][i]-h['X'][j]).max()<1e-12
 assert len(i)>=get(s.parents[1]/f'runs/stage13/path{n}/mesh.json')['retained']-10
 assert int((g['A'][i]!=0).sum())==np.count_nonzero(g['A']) and int((h['A'][j]!=0).sum())==np.count_nonzero(h['A'])
 assert np.isin(g['owner'],i).all() and np.isin(h['owner'],j).all()
 d={}
 for k in ('A','B','T','flow_P','flow_U','flow_V'):
  e=abs(g[k][i]-h[k][j]);d[k]={'max':float(e.max()),'weighted_rms':float(np.sqrt(np.average(e**2,weights=g['V'][i])))}
 def order(b):return np.lexsort((b['wall_X'][:,1],b['wall_X'][:,0],b['wall_zone']))
 u,t=order(g),order(h)
 assert np.allclose(g['wall_X'][u],h['wall_X'][t],atol=1.e-13,rtol=0)
 w=abs(g['W'][u]-h['W'][t]);a,b=summary(g),summary(h)
 return dict(reference=a,candidate=b,common_cells=len(i),diff=d,wall_max_K=float(w[:,16].max()),wall_mean_max_K=float(np.max(np.abs(np.array(a['wall_K'])-b['wall_K']))),
             film_delta_max_m=float(w[:,0].max()),cumulative_film_diff_kg_m=abs(a['cum_evap_kg_m']-b['cum_evap_kg_m']),
             vapor_abs_m2=abs(a['vap_m2']-b['vap_m2']),pool_abs_m2=abs(a['pool_m2']-b['pool_m2']),
             integrated_alpha_error_m2=float(g['V'][i]@abs(g['A'][i]-h['A'][j])))
def main():
 ref=w/'runs/stage12'/('primed2' if n==2 else 'both3')
 d=r/f'ref{n}'
 use=(d/'step104.dat.h5').exists()
 refrow=get(d/'result.json')['steps'] if use else list(csv.DictReader(rd(ref/'monitor.csv').lstrip('\ufeff').splitlines()))
 out=dict(pitch=n,full_reference='paired' if use else 'stage12')
 for mode in ('plain','adapt','ref'):
  l=r/f'{mode}{n}'
  if not (l/'step104.dat.h5').exists():continue
  z=get(l/'result.json');steps=z['steps']
  if len(steps)!=4:continue
  for k,x in enumerate(steps):
   assert abs(float(refrow[k]['dt_s'])-x['dt_s'])<1.e-14 and x['step']==int(refrow[k]['step'])
  summary0={k:sum(rr[k] for rr in steps) for k in ('solve_s','read_s','save_s','plan_s','loop_s','accepted_s','iterations')}
  summary0['incl_switch_s']=summary0['loop_s']-z['sessions'][0]['open_s']
  summary0['native_step_s']=summary0['solve_s']+summary0['save_s']
  summary0['macro_kg_m']=sum((x['evap']-x['cond'])*x['dt_s'] for x in steps)
  summary0['reference_macro_kg_m']=sum((float(x['evap'])-float(x['cond']))*float(x['dt_s']) for x in refrow[:4])
  diffs={}
  if mode!='ref':
   for k in (range(100,105) if use else [100,104]):
    a0=old/'base/seeded' if k==100 else (d/f'step{k}' if use else ref/'checkpoints/step00000104')
    a1=s/f'Path{n}/base/seeded' if k==100 else l/f'step{k}'
    diffs[k]=match(load(a0,True),load(a1))
  out[mode]=dict(performance=summary0,diffs=diffs)
  print(n,mode,summary0,flush=True)
 if 'plain' in out and 'adapt' in out:
  out['adapt_vs_plain']=leaf.compare(load(r/f'plain{n}/step104'),load(r/f'adapt{n}/step104'),True)
 L.emit(v/f'match{n}.json',out)
if __name__=='__main__':main()
