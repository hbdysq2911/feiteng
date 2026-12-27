"""Read-only accepted-step log export. Uses only Python's standard library."""
from pathlib import Path
import csv, datetime, re, sys, math
root=Path(__file__).resolve().parent
def kv(l):
 return {name:float(value) for name,value in re.findall(r'(\w+)=([-+.0-9eE]+)(?=\s|$)',l)}
def parse(p):
 seen={};ck={}; k=0; converged=0; it=0; vof=None; main=None
 with p.open(encoding="utf8",errors="replace") as stream:
  for ln in stream:
   if "Global Courant Number" in ln:
    m=re.search(r"Criteria\]\s*:\s*(\S+)",ln)
    if m:vof=float(m[1])
   if re.match(r"^\s*\d+\s+[-+.0-9]+e[-+]\d+\s+[-+.0-9]+e[-+]\d+\s+[-+.0-9]+e[-+]\d+\s+[-+.0-9]+e[-+]\d+\s+",ln):it+=1
   if re.search(r'!\s*\d+\s+solution is converged',ln):converged=1
   if "[PM-ACCEPTED-SOURCE]" in ln:
    d=kv(ln)
    if not all(s in d for s in ["time_s","dt_s","evap","cond","film","vapor_mass","raw_evap","raw_cond"]):continue
    k=int(d["step"])
    if k in seen:raise ValueError("Duplicate clock. Export one continuous run at a time.")
    seen[k]={**d,"iterations":it,"conv":converged,"VOF":vof};it=converged=0;vof=None
   if "[PM-ACCEPTED-DT]" in ln or "[PM AMR MARK]" in ln:
    d=kv(ln)
    if int(d.get("step",-1)) in seen:seen[int(d["step"])].update(d)
   if "[ASC APPLIED]" in ln:
    d=kv(ln);ck[int(d["step"])]=d
   if "cells (" in ln:
    match=re.search(r"cells\s*\(\s*(\d+)\s*/\s*(\d+)\s*/\s*([+-]?\d+)",ln)
    if match and k in seen:
     seen[k]["cells"]=int(match[2]);seen[k]["delta"]=int(match[3])
 if not seen:raise RuntimeError("No accepted sources in this transcript.")
 rows=[];e=c=f=0.;last=None
 ratio=lambda a,b:a*100/(a+b) if a+b>0 else ""
 for k,d in seen.items():
  if last is not None and (k!=last[0]+1 or abs(d['time_s']-d['dt_s']-last[1])>2e-12):raise RuntimeError(f"Gap at step {k}.")
  last=k,d["time_s"]
  e+=d["evap"]*d["dt_s"];c+=d["cond"]*d["dt_s"];f+=d["film"]*d["dt_s"]
  rows.append([k,d['time_s'],round((d["time_s"]-.1)*1e6,9),d["dt_s"]*1e6,d["iterations"],d["conv"],d['evap']*1e9,d['cond']*1e9,d["film"]*1e9,
   ratio(d["film"],d["evap"]),e*1e12,c*1e12,f*1e12,ratio(f,e),d["vapor_mass"]*1e12,
   d.get('VOF'),d.get('joint_raw_Co'),d.get('pabs_min_Pa'),(d["raw_evap"]-d["evap"])*1e9,
   d.get('refine'),d.get("coarsen_candidates"),d.get("cells"),d.get("delta"),ck.get(k,{}).get("added_vapor_kg",0.)*1e12,ck.get(k,{}).get("removed_liquid_kg",0.)*1e12])
 return rows
def main():
 if len(sys.argv)>1:
  p=Path(sys.argv[1]).resolve()
  if p.is_dir():p=p/'logs/fluent.trn'
 else:p=max((root/'solver/runs').glob('*/logs/fluent.trn'),key=lambda a:a.stat().st_mtime_ns)
 print("Read",p)
 rows=parse(p)
 out=(p.parent.parent/'reports' if p.parent.name=='logs' else p.parent)
 out.mkdir(exist_ok=True)
 dest=out/('lee_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.csv')
 with dest.open('x',newline='',encoding="utf-8-sig") as f:
  z=csv.writer(f)
  z.writerow("步号,流动时间_s,成核后_us,步长_us,迭代次数,检测到收敛提示,宏观正蒸发_ug每秒,宏观冷凝_ug每秒,膜蒸发_ug每秒,瞬时膜占比_pct,本段宏观正蒸发_ng,本段冷凝_ng,本段膜蒸发_ng,本段累计膜占比_pct,汽库存_ng,Fluent全局VOF_Co,联合原始相变Co,最小绝压_Pa,宏观正蒸发被削减_ug每秒,加密申请,粗化候选,网格总数,网格净增,清理额外加汽_ng,清理移除液体_ng".split(","))
  z.writerows(rows)
 print("Accepted steps",len(rows),"range",rows[0][0],rows[-1][0],"CSV",dest)
if __name__=="__main__": main()
