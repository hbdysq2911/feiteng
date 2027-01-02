"""Branch from a verified prior entry without replacing or truncating a run."""
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from launch import *
def choices(d):
 current=read(paths(d)[0])
 out=[{k:current[k] for k in ('step','time_s','dt_s','base','hash')}]
 for item in [paths(d)[1],*sorted((d/'checkpoints').glob('step*.json'),reverse=True)]:
  if item.is_file():
   m=read(item)
   if m['step']<=current['step'] and all(m['base']!=j['base'] for j in out):out.append(m)
 return out
def branch(d,m):
 src=verify(d,m)
 dst=d.parent/(time.strftime('%Y%m%d_%H%M%S')+'_branch_'+uuid.uuid4().hex[:6])
 dirs(dst);new=seed(dst,src,m['dt_s'])
 emit(dst/'parent.json',dict(run=d.name,parent_step=m['step'],hash=m['hash']))
 write_event(dst,'branch',run=d.name,parent_step=m['step'])
 emit(d.parent.parent/'latest_run.json',dict(name=dst.name))
 return dst
if __name__=='__main__':
 with (root/'run.lock').open('a+b') as fp:
  fp.seek(0);msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1)
  d=(root/'runs'/read(root/'latest_run.json')['name']).resolve()
  require(d.parent==(root/'runs').resolve(),'path')
  opts=choices(d)
  for k,x in enumerate(opts,1):print(k,'step',x['step'],'age_ms',round((x['time_s']-.1)*1000,9),x['base'])
  if not opts:raise SystemExit('No earlier checkpoint in this run.')
  n=int(input('Fork accepted checkpoint number, 0 to cancel: '))
  if not n:sys.exit(0)
  require(1<=n<=len(opts),'unknown checkpoint')
  print('Created',branch(d,opts[n-1]),'Use Server_Resume.cmd or Local_Resume.cmd next.')
