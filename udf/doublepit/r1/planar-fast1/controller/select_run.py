"""Select an existing run. Never delete, rewrite or rewind an accepted pair."""
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from launch import *
if __name__=='__main__':
 with (root/'run.lock').open('a+b') as fp:
  fp.seek(0);msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1)
  available=[]
  for p in sorted((root/'runs').glob('*/current.json'),reverse=True):
   m=read(p);m=m.get("progress100",{}).get("head",m)
   print(len(available)+1,p.parent.name,'step',m['step'],'age_ms',round((m['time_s']-.1)*1.e3,8))
   available.append(p.parent)
  k=int(input('Select run number, 0 to cancel: '))
  if not k:sys.exit(0)
  require(1<=k<=len(available),'number')
  d=available[k-1]
  verify(d,read(paths(d)[0]))
  emit(root/'latest_run.json',dict(name=d.name))
  print('Selected',d,'Run Server_Resume.cmd or Local_Resume.cmd.')
