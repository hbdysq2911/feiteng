"""Independent GUI-only speed/accuracy comparison for the 3D AMR pack."""
from pathlib import Path
import os,sys,time,json,csv,math,subprocess,hashlib,uuid,shutil,msvcrt
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
def read(f):return json.loads(f.read_bytes())
def sha(f):
 with open(f,'rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def emit(f,x):f.write_text(json.dumps(x,ensure_ascii=False,allow_nan=False,indent=2),'utf-8')
def check(x,msg):
 if not x:raise RuntimeError(msg)
def verify():
 m=read(root/'ab/manifest.json')
 for file,digest in m['files'].items():check(sha(root/file)==digest,'File changed '+file)
 return m
def runone(key,folder):
 m=verify();variant=root/'ab'/key;sys.path.insert(0,str(variant))
 import launch100 as L,amr,engine
 check(L.root==variant and Path(amr.__file__).resolve().parent==variant,'Wrong controller')
 cfg=read(root/'ab/test.json')
 check(cfg==m['cfg'],'Trial config changed')
 folder.mkdir()
 print(key,folder,'24 ranks, temperature relaxation',cfg['temperature_relax'],flush=True)
 L.provenance()
 check(cfg['server_processes']==24,'Unexpected rank count')
 amr.config(cfg)
 start=time.perf_counter()
 state=L.run(folder,cfg,24,True,base=root/'ab/start',dt=1.5e-7)
 check(state=='target','Stopped or cancelled. Excluding this branch.')
 cp=L.Checkpoints(folder,L.verify)
 check(not cp.replay and abs(cp.head['time_s']-m['end_s'])<1.e-12,'Endpoint mismatch')
 check(effective(folder)['nodes']==24,'Unexpected processor count')
 emit(folder/'verified.json',{'step':cp.step,'end':cp.head,'elapsed':time.perf_counter()-start})
def effective(folder):
 logs=[json.loads(z) for z in (folder/'events.jsonl').read_text('utf8').splitlines()]
 ready=[z for z in logs if z['event']=='ready']
 check(len(ready)==1,'Need a single continuous run')
 eff=read(folder/'sessions'/ready[0]['session']/'effective.json')
 cfg=read(root/'ab/test.json')
 check(ready[0]['temperature_relax']==eff['temperature_relax']==cfg['temperature_relax'],'Temperature relaxation changed')
 check(eff['nodes']==read(folder/'run_config.json')['threads'] and eff['step']==380 and abs(eff['dt']-1.5e-7)<1.e-17,'Unexpected processor count, starting step or dt')
 return {k:eff[k] for k in ['nodes','methods','controls','temperature_relax']}
def cost(folder):
 logs=[json.loads(z) for z in (folder/'events.jsonl').read_text('utf8').splitlines()]
 check(not any(z['event'] in ('reject','amr_failed','replay_begin','low_disk','pause_saved') for z in logs),'Repeat interrupted trial separately.')
 rows=list(csv.DictReader((folder/'monitor.csv').open(encoding='utf-8-sig')))
 wins=[z for z in logs if z['event']=='window']
 check(sum(z['end']-z['begin'] for z in wins)==len(rows),'Unmatched timing windows')
 secs=sum(z['elapsed_s'] for z in wins)
 s=lambda k:sum(float(row[k]) for row in rows)
 return {'steps':len(rows),'iterations':int(s('iterations')),'time_s':secs,'amr_s':s('amr_s'),'calculate_s':s('solve_s'),
         'physical_us':s('dt_s')*1e6,'mean_ns':s('dt_s')*1.e9/len(rows),'amr_count':sum(z['event']=='amr_ok' for z in logs)}
def audit(out,key):
 os.environ['CV4_READERS']=str(root)
 from accuracy import compare
 base=out/'ref';d=out/key
 check((d/'verified.json').is_file() and (base/'verified.json').is_file(),'Incomplete')
 check(effective(base)==effective(d),'Effective solver settings differ')
 b=cost(base);m=cost(d);check(abs(m['physical_us']-b['physical_us'])<1e-6,'Not matched')
 ans=compare(base,d)
 from overlay import overlay
 fld=overlay(base,d)
 ans['final_field']=fld
 emit(out/(key+'_audit.json'),ans)
 check(ans['same_end'],'Inconsistent end time')
 if key in ('calc','comm'):
  check(ans['same_dt'] and ans['cell'] is not None and max(ans['monitor'].values())==max(ans['wall29'])==max(ans['cell'].values())==0,'Mismatch. Inspect audit before proceeding.')
 bounded=ans['outside_pct'] is not None and ans['outside_pct']<=3 and ans['film_pct'] is not None and ans['film_pct']<=5 and ans['Tw_max_K']<=.2 and not ans['detail']['outside_below_one_initial_bulk_cell']
 m.update(VOF_L1_pct=fld['alpha_v_L1_pct'],VOF_linf=fld['alpha_v_linf'],fluid_dT_K=fld['temperature_fluid_linf_K'],outside_abs_m3=ans['outside_abs_m3'],trial=key,ratio_vs_ref=b['time_s']/m['time_s'],outside_pct=ans['outside_pct'],film_pct=ans['film_pct'],Tw_K=ans['Tw_max_K'],
          peak_film_curve_delta_um=ans['delta_max_abs_m']*1.e6,wall_delta_um=ans['wall_thickness_m']*1.e6,matched_wall_steps=ans['matched_wall_steps'],pressure_low_delta_Pa=ans['pressure']['min_change_Pa'],pressure_high_delta_Pa=ans['pressure']['max_change_Pa'],short_window_metrics=bounded,events_validated=False)
 emit(out/(key+'_speed.json'),m)
 return m
def main():
 if len(sys.argv)==4 and sys.argv[1]=='--one':
  return runone(sys.argv[2],Path(sys.argv[3]))
 m=verify()
 if sys.argv[1:]==['--check']:
  print('Bench OK',list(m['order']),m['end_s']);return
 mode=input("Enter 1 for reference + compute + communication, 2 to include larger dt trials. Enter to cancel. ").strip()
 if mode not in ('1','2'):return
 order=m['order'][:3] if mode=='1' else m['order']
 print('24 reserved ranks per trial. No other workloads on those cores. Each Fluent GUI waits for confirmation.')
 print('Keep settings unchanged. Use the controller dialog, not Fluent Calculate. Full sequence:',order)
 if input('Type GUI to open the first case. ').strip()!='GUI':return
 out=root/'ab_runs'/(time.strftime('%Y%m%d_%H%M%S')+'_'+uuid.uuid4().hex[:6])
 check(shutil.disk_usage(root).free>10e9,'Reserve 10 GB before the comparison')
 out.mkdir(parents=True)
 print('Separate output:',out,flush=True)
 print('To stop a trial after a step, create a file named PAUSE in the active trial folder. Do not use production Pause.cmd.')
 with (root/'run.lock').open('a+b') as f:
  f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
  for key in order:
   subprocess.run([sys.executable,'-B','-X','utf8',str(Path(__file__).resolve()),'--one',key,str(out/key)],check=True)
   if key=='ref':emit(out/'ref_speed.json',cost(out/key));continue
   row=audit(out,key)
   print(json.dumps(row,indent=2),flush=True)
   with (out/'compare.csv').open('a',encoding='utf-8-sig',newline='') as q:
    cw=csv.DictWriter(q,fieldnames=list(row))
    if not q.tell():cw.writeheader()
    cw.writerow(row)
 print('Done. Read compare.csv and the audit files. Event times and full-duration speed remain unverified.')
if __name__=='__main__':main()
