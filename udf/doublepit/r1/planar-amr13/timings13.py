from model import *
import csv,statistics,math
def audit():
 data={};load=list(csv.DictReader(rd(v/'load.csv').splitlines()))
 for n in (2,3):
  sub0=data[n]={}
  for k in ['ref','plain','adapt','adaptr']:
   tag=k+str(n) if k!='adaptr' else 'adapt'+str(n)+'r'
   p=r/tag/'result.json'
   if not p.is_file():continue
   d=get(p);rows=d['steps']
   if len(rows)!=(4 if k!='adaptr' else 1):continue
   assert [z['step'] for z in rows]==([105] if k=='adaptr' else [101,102,103,104])
   assert all(abs(z['dt_s']*1e9-want)<1e-8 for z,want in zip(rows,([21.952] if k=='adaptr' else [15.625,17.5,19.6,21.952])))
   assert all(z['evap']==z['raw_evap'] and z['cond']==z['raw_cond'] and z['pabs_min_Pa']>0 and z['joint_raw_Co']<=.9 for z in rows)
   info=d['sessions'][0]
   for x in rows:
    assert (p.parent/f"wall{x['step']}.npz").exists()
    l=[q for q in load if x['solve_epoch']<=float(q['epoch'])<x['solve_epoch']+x['solve_s']]
    x['cpu']=[float(q['cpu_percent']) for q in l];x['workers']=[int(q['all_fluent_mpi_processes']) for q in l]
   q={key:sum(x[key] for x in rows) for key in ('solve_s','save_s','read_s','loop_s','accepted_s','plan_s','iterations')}
   workers=sum((x['workers'] for x in rows),[]);cpu=sum((x['cpu'] for x in rows),[])
   q.update(processes=[min(workers),max(workers)] if workers else [],cpu=sum(cpu)/len(cpu) if cpu else 0,
            cells=rows[0]['totals']['cells'],open_s=info['open_s'],switch_s=info.get('switch_s',0.),native_s=info.get('native_s',0.),
            staging_s=info['staging_s'],all_s=d.get('with_close_s'),full_s=q['loop_s']-info['open_s'],
            per_iter_s=q['solve_s']/q['iterations'],steps=rows)
   sub0[k]=q
 p=v/'elapsed.json';put(p,json.dumps(data,indent=2))
 with (a/'steps.csv').open('w',newline='',encoding='utf-8-sig') as f:
  c=csv.writer(f);c.writerow(['间距mm','分支','步','植核后ns','步长ns','单元','迭代','求解s','写档s','回读s','标记判定s','标记写入s','含核验切换s','总s不含新会话','最低绝压Pa','最高绝压Pa','联合Co','蒸发kg/(m s)','冷凝kg/(m s)','膜kg/(m s)','总汽面积m2','坑外汽面积m2','平台K','左坑K','右坑K','同期CPU%','同期全机Fluent MPI进程数样本'])
  for n,d in data.items():
   for k,z in d.items():
    for j,t in enumerate(z['steps']):
     c.writerow([n,k,t['step'],t['age_ms']*1.e6,t['dt_s']*1.e9,t['totals']['cells'],t['iterations'],t['solve_s'],t['save_s'],t['read_s'],t['plan_s'],z['staging_s'] if not j else 0,z['switch_s'] if not j else 0,t['loop_s']-(z['open_s'] if not j else 0),t['pabs_min_Pa'],t['pmax_Pa'],t['joint_raw_Co'],t['evap'],t['cond'],t['film'],t['totals']['vap_m2'],t['pit_outside_m2'],t['Tw35_K'],t['Tw38_K'],t['Tw39_K'],statistics.mean(t['cpu']) if t['cpu'] else None,','.join(map(str,t['workers']))])
 return data
if __name__=='__main__':
 for n,d in audit().items():
  for k,j in d.items():print(n,k,j['cells'],round(j['solve_s'],2),round(j['save_s'],2),round(j['full_s'],2),round(j['cpu'],2),j['processes'],flush=True)
