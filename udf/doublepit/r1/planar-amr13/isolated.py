from model import *
import os,psutil,time
from series13 import available
def busy():
 return sum((p.info['name'] or '').lower()=='fl_mpi2510.exe' for p in psutil.process_iter(['name']))
def log(*args):print(time.ctime(),*args,flush=True)
def launch(cmd,tag,exe=sys.executable):
 label=v/'isolated'/tag
 log(tag,available(),busy())
 with label.with_suffix('.out').open('xb') as a0,label.with_suffix('.err').open('xb') as b:
  rc=subprocess.call([exe,'-B','-X','utf8',*cmd,'--isolated'],cwd=s,stdout=a0,stderr=b)
 log('finished',tag,rc)
 if rc:raise RuntimeError('failed '+tag)
if len(sys.argv)>1:
 while psutil.pid_exists(int(sys.argv[1])):time.sleep(2)
py=rel/'DoubleB6_2D_2mm_Long1/runtime/python.exe'
for n,order in [(2,['ref','adapt','plain']),(3,['plain','adapt','ref'])]:
 for kind in order:
  d=r/'isolated'/(kind+str(n))
  if (d/'step104.dat.h5').is_file():continue
  limit=time.monotonic()+220
  while busy() or available() < (6.1 if kind=='ref' else 4.6):
   if time.monotonic()>=limit:log('still busy',busy(),available());sys.exit(2)
   time.sleep(3)
  launch(['native_amr.py',kind,str(n),'4'],kind+str(n),py)
 if not (v/'isolated'/f'match{n}.json').exists():
  label=f'match{n}'
  if (v/'isolated'/(label+'.out')).exists():label+='_'+str(time.time_ns())
  launch(['match13.py',str(n)],label)
log('complete')
