import csv,time,ctypes,sys,psutil
from pathlib import Path
s=Path(__file__).resolve().parent;w=s.parents[1]
v=w/'validation/stage13'
if '--isolated' in sys.argv:v=v/'isolated';sys.argv.remove('--isolated')
a=(ctypes.c_ulonglong*8)();a[0]=64
ids=[int(q) for q in sys.argv[1:]]
resume_log=v.name=='isolated' and (v/'load.csv').exists()
with (v/'load.csv').open('a' if resume_log else 'x',newline='') as f:
 c=csv.writer(f)
 if not resume_log:c.writerow(['local','epoch','cpu_percent','free_physical_MB','free_commit_MB','all_fluent_mpi_processes'])
 while any(psutil.pid_exists(k) for k in ids):
  load=psutil.cpu_percent(interval=5)
  ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(a))
  active=sum((p.info['name'] or '').lower()=='fl_mpi2510.exe' for p in psutil.process_iter(['name']))
  c.writerow([time.strftime('%H:%M:%S'),time.time(),load,int(a[2]/1.e6),int(a[4]/1.e6),active]);f.flush()
