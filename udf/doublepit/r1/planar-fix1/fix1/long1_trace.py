"""Parse a single planar calculate() transcript. Acceptance requires positive evidence."""
import json,math,re,time
from pathlib import Path
NUM=r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?'
def real(x):return float(x.replace('D','e').replace('d','e'))
ROW=re.compile(r'^[ \t]*(\d+)[ \t]+('+NUM+r')[ \t]+('+NUM+r')[ \t]+('+NUM+r')[ \t]+('+NUM+r')(?=\s|$)',re.M)
DONE=re.compile(r'![ \t]*(\d+)[ \t]+solution[ \t]+is[ \t]+converged\b',re.I)
BAD=re.compile(r'\[PM-(?:FAST FIELD|P FINAL FIELD|RFIX-CACHE)|collective stop|error at node|error object|^\s*error:|floating point exception|divergence detected|unsafe dt|invalid owned fluid|invalid published cache|^.*(?:terminated abnormally|fatal signal|segmentation fault)',re.I)
TAG=('PM-ACCEPTED-SOURCE','PM-ACCEPTED-DT','DP')
KEYS=(('time_s','dt_s','evap','cond','film','raw_evap','raw_cond','vapor_mass'),('pabs_min_Pa','joint_raw_Co','net_raw_volume_fraction','source_shadow_0p5_s'),('attached','detached','largest','total50','patches','degenerate'))
def values(line):
 return {key:real(val) for key,val in re.findall(r'\b(\w+)=('+NUM+r')(?=\s|$)',line)}
def decode(data):
 return re.sub(r'\x1b\[[0-9;]*[A-Za-z]','',data.decode('utf-8',errors='replace')).replace('\r','')
def inspect(text,k,cap):
 err=next((b.strip()[:520] for b in text.splitlines() if BAD.search(b)),None)
 rows=ROW.findall(text);ok=DONE.findall(text)
 dt=re.findall(r'\bphysical-dt\s+('+NUM+r')',text)
 actual=re.findall(r'\[R1-DT\][^\n]*next_s=('+NUM+r')',text)
 if actual:dt=actual
 tags=[re.findall(r'\['+t+r'\][ \t]+step='+str(k)+r'[ \t]+([^\n]+)',text) for t in TAG]
 diag=dict(step=k,limit=cap,records=len(rows),last_id=int(rows[-1][0]) if rows else None,converged_id=int(ok[-1]) if ok else None,
           residuals=dict(zip(('continuity','x','y','energy'),map(real,rows[-1][1:]))) if rows else {},
           dt_printed=real(dt[-1]) if dt else None,iterations=(int(rows[-1][0])-int(rows[0][0])) if rows else 0,
           markers=[len(z) for z in tags],error=err)
 # Interleaved MPI lines can put pabs on another line than the rank prefix.
 neg=[real(z) for z in re.findall(r'\bpabs=('+NUM+r')',text) if real(z)<=0]
 if neg:diag['nonpositive_example_Pa']=min(neg)
 if err and neg and ('PM-FAST FIELD' in text or 'PM-P FINAL FIELD' in text):reason='nonpositive_pressure'
 elif err:reason='solver_or_udf'
 elif not rows or diag['iterations']<1:reason='missing_residuals'
 elif not all(math.isfinite(a) for a in diag['residuals'].values()):reason='invalid_residual'
 elif not ok or int(ok[-1])!=diag['last_id']:
  reason='iteration_limit' if diag['iterations']>=cap or (len(rows)>=cap and re.search(r'\s0:00:00\s+0\s*$',text,re.M)) else ('missing_convergence' if not ok else 'iteration_mismatch')
 elif any(z!=1 for z in diag['markers']):reason='missing_or_duplicate_markers'
 else:reason='ok'
 diag['reason']=reason
 vals=[]
 if reason=='ok':
  for keys,found in zip(KEYS,tags):
   data=values(found[0])
   if not all(key in data and math.isfinite(data[key]) for key in keys):diag['reason']='invalid_marker';break
   vals.append(data)
 return diag,vals
def read_chunk(path,off,k,cap,budget=4.0):
 deadline=time.monotonic()+budget
 while True:
  with path.open('rb') as h:
   h.seek(off);txt=decode(h.read())
  if ('[DP] step='+str(k)+' ') in txt and re.search(r'\[DP\] step='+str(k)+r' [^\n]*degenerate=\d+[^\n]*\n',txt):break
  if time.monotonic()>=deadline or any(BAD.search(line) for line in txt.splitlines()):break
  time.sleep(.08)
 diag,data=inspect(txt,k,cap)
 return diag,data,txt
def describe(q):
 return ('step=%s reason=%s last/converged=%s/%s it=%s/%s dt=%s residuals=%s markers=%s error=%s'%
         (q['step'],q['reason'],q['last_id'],q['converged_id'],q['iterations'],q['limit'],q['dt_printed'],q['residuals'],q['markers'],q['error']))+(' pabs_example_Pa='+str(q['nonpositive_example_Pa']) if 'nonpositive_example_Pa' in q else '')
def tail(path,cap=90):
 body=decode(path.read_bytes())
 if 'Updating solution at time level N...' not in body:return None
 body=body.rsplit('Updating solution at time level N...',1)[1]
 ks=re.findall(r'(?:\[DP\] step=|time step = )(\d+)',body)
 dts=re.findall(r'\[R1-DT\] step=(\d+)',decode(path.read_bytes()))
 resume=re.findall(r'RESUMED accepted t=\S+ step=(\d+)',decode(path.read_bytes()))
 k=int(ks[-1]) if ks else int((dts or resume or ['-1'])[-1])+1
 return inspect(body,k,cap)[0]
if __name__=='__main__':
 import sys
 for src in sys.argv[1:]:
  f=Path(src)
  for p in ([f] if f.is_file() else sorted(f.rglob('native.trn'))):
   q=tail(p)
   if q:print(p.parent.name,describe(q))
