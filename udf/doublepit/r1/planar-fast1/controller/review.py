"""Build an offline, self-contained local timeline. Does not launch a solver."""
import sys,os,json,csv
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
def head(d):
 m=json.loads((d/'current.json').read_bytes())
 return m.get('progress100',{}).get('head',m)
def build(d,steps=None):
 limit=head(d)['step'] if (d/'current.json').exists() else 2**31
 files=sorted(p for p in (d/'frames').glob('*.png') if int(p.stem)<=limit)
 points=[]
 if steps is None:
  steps=[json.loads(p.read_bytes()) for p in sorted((d/'stats').glob('*.json')) if int(p.stem)<=limit]
 if not files or not steps:raise RuntimeError('No accepted frame yet.')
 by={row['step']:row for row in steps}
 frames=[(int(f.stem),f.as_posix().split('/')[-1]) for f in files if int(f.stem) in by]
 names=['step','age_ms','dt_s','iterations','continuity','pmax_Pa','vapor_m2','pit_outside_m2','film','delta_max_m','Tw38_K','Tw39_K','Tw35_K']
 every=max(1,len(steps)//2000)
 keep={n for n,f in frames}
 for i,x in enumerate(steps):
  if i%every==0 or x['step'] in keep or i==len(steps)-1:points.append([x[k] for k in names])
 html=(root/'review_template.html').read_text('utf8')
 html=html.replace('PITCH_MM',str(json.loads((root/'planar.json').read_bytes())['pitch']))
 html=html.replace('/*RUN_DATA*/',json.dumps(dict(x=points,frames=frames),allow_nan=False))
 p=d/'review.html';p.write_text(html,encoding='utf8');return p
if __name__=='__main__':
 d=root/'runs'/json.loads((root/'latest_run.json').read_bytes())['name']
 p=build(d);print(p);os.startfile(str(p))
