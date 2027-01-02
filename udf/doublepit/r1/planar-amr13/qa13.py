from model import *
import csv,re,math
import numpy as np
def main(n):
 sys.path[:0]=[str(s),str(s.parent/'stage12'/('I2' if n==2 else 'D3')),str(s.parent/'stage12/amr')]
 import match13 as eq
 from engine import emit,pair
 final={}
 for tag in ('plain','adapt','ref','adaptr'):
  p=r/(f'adapt{n}r' if tag=='adaptr' else f'{tag}{n}')
  info=get(p/'result.json')
  step=105 if tag=='adaptr' else 104
  assert info['steps'][-1]['step']==step
  sums=[]
  case=p/f'step{step}'
  for rec in info['steps']:
   j=rec['step']
   assert rec['film']==0. and rec['totals']['film_kg_m']==0 and rec['pit_outside_m2']==0
   out=p/f'wall{j}.npz'
   with np.load(out) as buf:
    assert buf['udm20_48'].shape==(29,{2:728,3:767}[n])
    assert np.isfinite(buf['udm20_48']).all()
    assert buf['step']==j and abs(buf['time_s']-rec['time_s'])<1.e-13
    assert np.all(buf['udm20_48'][28]==j)
    assert np.all(buf['udm20_48'][0]==0)
   assert rec['raw_evap']==rec['evap'] and rec['raw_cond']==rec['cond']
   sums.append(sum(f.stat().st_size for f in pair(p/f'step{j}'))+out.stat().st_size)
  final[tag]=dict(steps=len(sums),saved_total_B=sum(sums),pair_plus_wall_mean_MB=np.mean(sums)*1e-6,files={x.name:sha(x) for x in [*pair(case),p/'result.json']})
  if tag=='adaptr':
   ref=w/'runs/stage12'/('resume-primed2' if n==2 else 'resume-both3')/'checkpoints/step00000105'
   final['restart_at105']=eq.match(eq.load(ref,True),eq.load(case))
   rows=get(p/'probe.json')
   assert len(rows)==2 and rows[-1]['roundtrip']['pass_state']
   final['probe']=rows[-1]['roundtrip']
 emit(v/f'checks{n}.json',final)
 print(n,final['restart_at105']['vapor_abs_m2'],final['probe'],flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
