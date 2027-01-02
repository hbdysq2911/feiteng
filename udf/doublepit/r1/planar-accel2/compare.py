from metrics import *
import traceback,contextlib,io
def jobs(n):
 for q in ['base','energy' if n==3 else 'energy-new','both','startup','primed','tight','refplus','jac','jstrict','jhalf','jmid','jsafe','jref','jlite','jmod','jac-b','base-b','jbase','best','final','fast']:
  d=directory(n,q)
  if (d/'current.json').exists() and get(d/'current.json')['step']>=104:yield q
def compare(n,q,p):
 z=v/f'{q}{n}_vs_{p}.json'
 if not z.is_file():
  with contextlib.redirect_stdout(io.StringIO()):run(n,q,p)
 return get(z)
def summary(n,q,p):
 j=compare(n,q,p)
 x=j['timing'];e=j['delta'];k=e['cell'];tr=e['track']
 vals=dict(mm=n,test=q,ref=p,its=' '.join(map(str,x['iterations'])),it=x['meanIt'],seconds=x['seconds'],solve=x['solve'],other=x['seconds']-x['solve'],wall_speedup=x['speed'],solve_ratio=x['solve_speed'],iteration_cost=x['solve']/x['meanIt'],peak_active=x['peak_active'],Pmin=x['min_abs_Pa'])
 for f in ('SV_T','SV_U','SV_V','SV_P','SV_VOF'):
  for m in ('inf','rms','rel2'):vals[f+'_'+m]=k[f][m]
 for f in ('vapor_mass','vapor_m2','evap','cond','pabs_min_Pa','pmax_Pa','Qfilm_W_m','delta_max_m','covered_length_m'):
  for m in ('inf','rel2'):vals[f+'_'+m]=tr[f][m]
 vals.update(phase_bin_changes=k['phase_bin_changes'],wall_max=e['max_Tw_K'])
 return vals
def generate():
 rows=[]
 for n in (2,3):
  names=list(jobs(n))
  for q in names:
   for p in ('base','fast','refplus'):
    if p not in names or q==p or q=='fast' or p=='fast' and q!='base':continue
    try:
     vals=summary(n,q,p);rows.append(vals)
     if p=='base' or q=='base' and p=='fast':print(n,q,p,vals['it'],*[round(vals[k],5) for k in ('seconds','solve','wall_speedup','iteration_cost')],*[f"{vals[k]:.2g}" for k in ('SV_T_inf','SV_P_inf','SV_VOF_inf','evap_rel2')])
    except Exception:
     print(n,q,p,'error');traceback.print_exc()
 if rows:
  with (v/'comparisons.csv').open('w',newline='',encoding='utf-8-sig') as f:
   z=csv.DictWriter(f,fieldnames=rows[0]);z.writeheader();z.writerows(rows)
if __name__=='__main__':generate()
