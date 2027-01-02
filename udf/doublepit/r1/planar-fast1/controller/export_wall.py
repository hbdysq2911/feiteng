"""Export one accepted time as an Excel-readable wall table without changing the run."""
import os,sys,json,csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
def head(d):
 m=json.loads((d/'current.json').read_bytes())
 return m.get('progress100',{}).get('head',m)
def dump(d,k):
 tag=f'{k:08d}';state=head(d)
 if k>state['step']:raise ValueError('Step not accepted')
 with np.load(d/'wall'/(tag+'.npz')) as z:
  data=z['udm20_48'].T.copy();g=str(z['grid']);step=int(z['step']);t=float(z['time_s'])
 with np.load(d/'grids'/(g+'.npz')) as m:
  idx=m['wall_id'];a=np.column_stack((m['wall_zone'],idx+1,m['wall_xyz_m'],m['length_m'],data))
 if k!=step or not (data[:,-1]==k).all():raise ValueError('Stale wall')
 columns=['zone','CFF_face_1based','x_m','y_m','length_m','delta_m','alpha_v','state','birth_s','time_s','wet_count','generation','delta0_m','sweep_count','last_sweep_s','stats_s','signature','evap_cum_kg_m','udm33','rewet_count','qfilm_W_m2','Tw_K','front_m_s','Rm_m','Ca','reject','udm41','rho_l','udm43','udm44','predicted','end_reason','seed_s','step']
 assert a.shape[1]==len(columns)
 dest=d/('wall_'+tag+'.csv')
 with dest.open('w',encoding='utf-8-sig',newline='') as f:
  writer=csv.writer(f);writer.writerow(columns);writer.writerows(a)
 return dest
if __name__=='__main__':
 root=Path(__file__).resolve().parent;d=root/'runs'/json.loads((root/'latest_run.json').read_bytes())['name']
 k=head(d)['step'];step=input('Fluent step (Enter = '+str(k)+'): ').strip()
 print(dump(d,int(step or k)))
