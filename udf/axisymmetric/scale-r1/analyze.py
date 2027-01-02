"""First departure and post-departure vapor retention, using the final accepted lineage."""
import json,csv,math,sys,statistics,sqlite3
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import records_r1 as R
from server import ROOT,IDS,store,read
LC=1e3*math.sqrt(.059/((998.2-.5542)*9.81))
def summary(m,rows,post_ms):
    w={};cap=m['capacity_mm3'];last=None;minimum=None;end=None
    ml=total=clean=0.;count=0;peak=0.;ejected=0.
    result=dict(id=m['id'],D_mm=m['mouth_mm'],volume_mm3=cap,seed_mm3=m['seed_mm3'],Bo=(m['mouth_mm']/LC)**2,
                overpressure_Pa=m['jump_Pa'],status='not_run')
    for a in rows:
        count+=1
        R.event(w,a)
        total+=a['macro_kg'];ml+=a['film_kg'];clean+=a['axis_added_vapor_kg']
        if a['axis']:ejected+=1
        peak=max(peak,a['pool_mm3'])
        if w.get('td') is not None:
            if minimum is None:
                minimum=min(q['pit_mm3'] for q in (history+[a]) if q['step']>=w['step'])
                result.update(t_d_ms=(w['td']-.1)*1000,D_d_mm=w['diameter'],V_d_pit_mm3=history[0]['pit_mm3'])
            t0=w['td']+.001*post_ms
            if a['t']<=t0:minimum=min(minimum,a['pit_mm3'])
            if end is None and a['t']>=t0 and last and last['t']<=t0:
                z=(t0-last['t'])/(a['t']-last['t'])
                end=(1-z)*last['pit_mm3']+z*a['pit_mm3']
                minimum=min(minimum,end)
        if last is None:history=[]
        history=(history+[a])[-2:]
        last=a
    if not last:return result
    result.update(status='complete_tail' if end is not None else 'partial_tail' if 'td' in w else 'right_censored',
        records=count,age_ms=last['age_ms'],Vpit_last_mm3=last['pit_mm3'],pool_max_mm3=peak,
        macro_net_kg=total,LL_kg=ml,LL_J=ml*2256400.,axis_added_vapor_kg=clean,axis_actions=ejected)
    if end is not None:
        result.update(post_ms=post_ms,V_ret_mm3=end,eta_ret=end/cap,eta_min=minimum/cap,V_min_mm3=minimum,
                      D_equiv_ret_mm=(6*end/math.pi)**(1/3))
    return result
def linear(x,y):
    mx=statistics.mean(x);my=statistics.mean(y);ss=sum((u-mx)**2 for u in x)
    if ss==0:raise ValueError('Singular data')
    b=sum((u-mx)*(v-my) for u,v in zip(x,y))/ss
    return my-b*mx,b
def compare(rows):
    import numpy as np
    q=[x for x in rows if x.get('D_d_mm',0)>0]
    report={'n_observed':len(q),'n_total':len(rows),'capillary_length_mm':LC,'model':'(D_d/lc)^3=a+b*D/lc'}
    if len(q)<4: return dict(report,status='Insufficient observed departures. No fit.')
    x=[r['D_mm']/LC for r in q];y=[(r['D_d_mm']/LC)**3 for r in q]
    a,b=linear(x,y);loss=[];flat=[];pred=[]
    for i,j in enumerate(q):
        u,v=x[:i]+x[i+1:],y[:i]+y[i+1:]
        p,h=linear(u,v)
        yhat=p+h*x[i]
        if yhat<=0:return dict(report,status='Rejected: nonpositive held-out prediction',a=a,b=b)
        pred.append(dict(id=j['id'],pred_mm=yhat**(1/3)*LC,observed_mm=j['D_d_mm']))
        loss.append(abs(pred[-1]['pred_mm']-j['D_d_mm']))
        flat.append(abs(statistics.mean(v)**(1/3)*LC-j['D_d_mm']))
    return dict(report,status='diagnostic only: verify pinning and censoring',a=a,b=b,
        positive_slope=b>0,leave_one_out_MAE_mm=statistics.mean(loss),constant_baseline_MAE_mm=statistics.mean(flat),held_out=pred)
def main():
    out=ROOT/'analysis';out.mkdir(exist_ok=True)
    results=[]
    for key in sorted(IDS):
        job=ROOT/'cases'/key;m=read(job/'geometry.json');db=job/'out/accepted.sqlite';file=job/'out/resume.json'
        if not (db.exists() and file.exists()):res=summary(m,[],1.)
        else:
            d=read(file)
            with sqlite3.connect(db) as con:
                def series():
                    with (out/(key+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
                        w=None
                        for rid,x in R.branch(con,d['head']):
                            row={k:z for k,z in x.items() if isinstance(z,(int,float)) or z is None}
                            row.update(row_id=rid,field=x.get('field',''),archive=x.get('archive',''))
                            if w is None:w=csv.DictWriter(f,fieldnames=list(row));w.writeheader()
                            w.writerow(row)
                            yield x
                res=summary(m,series(),d['settings']['post_ms'])
                if not d['done']:res['status']='running_or_paused'
        results.append(res)
        print(key,res['status'],res.get('age_ms','-'),res.get('eta_ret','-'))
    with (out/'summary.csv').open('w',newline='',encoding='utf-8-sig') as f:
        keys=list(dict.fromkeys(k for row in results for k in row))
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(results)
    store(out/'fit.json',compare(results))
if __name__=='__main__':main()
