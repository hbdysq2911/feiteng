"""Read-only estimate based on actual accepted step lengths, not wall clock per iteration."""
import json,math,statistics
from pathlib import Path
root=Path(__file__).resolve().parent
def read(path):return json.loads(path.read_bytes())
def estimate(d,target):
 c=read(d/'current.json');state=c.get('progress100',{});k=state.get('head',c)['step']
 first=state.get('start',dict(step=100))['step']
 if k<=first:raise SystemExit('No accepted step yet.')
 rr=[read(d/'stats'/f'{j:08d}.json') for j in range(max(first+1,k-999),k+1)]
 assert all(t['step']==k-len(rr)+1+i and t['dt_s']>0 for i,t in enumerate(rr))
 print(d)
 print('Accepted step',k,'  Saved Fluent pair',c['step'],'  Age (ms)',round(rr[-1]['age_ms'],9))
 for n in sorted(set(min(len(rr),j) for j in [100,1000])):
  tail=rr[-n:];dt=math.fsum(z['dt_s'] for z in tail)*1000
  sec=math.fsum(z['cycle_s'] for z in tail);solve=math.fsum(z['solve_s'] for z in tail)
  remain=max(0.,target-rr[-1]['age_ms'])
  print('Last %d accepted steps, %.8g ms advanced'%(n,dt))
  print('  Mean dt %.4g ns, iterations %.2f, retries in accepted records %d'%(dt*1.e6/n,statistics.mean(z['iterations'] for z in tail),sum(z['retries'] for z in tail)))
  print('  Seconds/step %.3f (Fluent %.3f, controller and output %.3f)'%(sec/n,solve/n,(sec-solve)/n))
  if n>=100:print('  At this rate %.3f h/ms, %.3f days remaining to %.5g ms'%(sec/3600/dt,sec/86400/dt*remain,target))
  else:print('  Startup sample only. Projection available after 100 accepted steps.')
 print('Excludes failed trials, startup, replay, pauses and work outside cycle timers.')
 print('Not a detachment forecast. Interface motion and step sizes change over time.')
if __name__=='__main__':
 d=(root/'runs'/read(root/'latest_run.json')['name']).resolve()
 if d.parent!=(root/'runs').resolve():raise ValueError('run path')
 estimate(d,float(read(root/'settings.json')['target_age_ms']))
