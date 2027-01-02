"""Independent geometry replay of the tracking boxes on reconstructed backgrounds.
No field transfer or CFD, all lengths in mm except where explicitly labelled."""
import json,sys,time
from pathlib import Path
import numpy as np
from track13 import envelope
def trajectory(poses,sub):
 prev=[(x,0.,.03) for x,y,r in poses[0]]
 yield -1,prev
 for j,circles in enumerate(poses):
  start=np.array(prev);end=np.array(circles)
  if len(circles)!=len(start):end=np.repeat(end,len(start),axis=0)
  for step in range(1,sub+1):
   yield j-1+step/sub,start+(end-start)*(step/sub)
  prev=circles
def replay(mesh,config,sub):
 f=np.load(mesh/'cells.npz')
 n=len(f['zones']);t=f['tri'][f['zones']==206].astype(float)
 x,y=t.mean(1).T
 e=np.sqrt(np.abs(np.linalg.det(t[:,1:]-t[:,:1]))*2/np.sqrt(3.))
 rho=np.linalg.norm(t-t.mean(1)[:,None,:],axis=2).max(1)
 selected=np.zeros(len(y),bool)
 base=y>.94
 layers=[];old=np.zeros(len(y),bool);xy=[]
 for j,disks in trajectory(config['circles_mm'],sub):
  distance=np.min([np.hypot(x-c,y-h)-r for c,h,r in disks],axis=0)
  # Outer bound on the set of parent triangles touching the analytic bubble.
  gas=distance<=rho
  near=base&(distance<=rho+.15)
  bridge=np.zeros(len(y),bool)
  if len(disks)==2:
   left,right=disks
   bridge=base&(x>=left[0])&(x<=right[0])&(abs(y-left[1])<.12)
  missing=base&~selected
  now=time.perf_counter()
  want,hold=envelope(x,y,x[gas|old],y[gas|old],config['pitch_mm'])
  nxt=base&(want|(selected&hold))
  ms=1.e3*(time.perf_counter()-now)
  sizes=np.where(nxt,.5*e,e)[np.abs(distance)<=rho]*1.e3
  out=dict(key=j,disks=np.array(disks).tolist(),mark_ms=ms,enter=int((nxt&~selected).sum()),leave=int((selected&~nxt).sum()),
      cells=n+3*int(nxt.sum()),miss_contact=int((gas&missing).sum()),miss_guard=int((near&missing).sum()),miss_bridge=int((bridge&missing).sum()),
      after=int(((near|bridge)&~nxt).sum()),eq_edge_um=np.percentile(sizes,[50,95,100]).tolist())
  if j>=0 and j==int(j):
   # Compact outline of the actual selected parent set in 0.1 mm horizontal strips.
   strips=np.floor(y[nxt]*10).astype('i4');xx=x[nxt]
   out['bounds']=[[int(k),float(xx[strips==k].min()),float(xx[strips==k].max())] for k in np.unique(strips)]
  layers.append(out);old=gas;selected=nxt
 return dict(sub=sub,frames=layers,summary={k:max(row[k] for row in layers) for k in ['miss_contact','miss_guard','miss_bridge','after','cells']},
             switches=sum(row['enter']+row['leave']>0 for row in layers),median_mark_ms=float(np.median([row['mark_ms'] for row in layers])))
if __name__=='__main__':
 mesh,frames,out=map(Path,sys.argv[1:4])
 cfg=json.loads(frames.read_bytes())
 stats=[replay(mesh,cfg,d) for d in [1,2,4,12]]
 out.write_text(json.dumps(stats),'utf8')
 for z in stats:print(cfg['pitch_mm'],z['sub'],z['summary'],z['switches'],round(z['median_mark_ms'],4))
