import sys,tempfile,subprocess,json,io,contextlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from server import *
from analyze import summary,compare
import records_r1 as R
def check():
    c=read(ROOT/'queue.json')
    try:validate(dict(c,rank_budget=65))
    except ValueError:pass
    else:raise AssertionError('bad rank cap')
    results={}
    with tempfile.TemporaryDirectory() as f:
        root=Path(f)
        c.update(stagger_s=0)
        ok=lambda:(True,'')
        def launch(name,code):
            return subprocess.Popen([sys.executable,'-B','-c','import time; time.sleep(2.2);raise SystemExit('+str(code)+')'])
        for jobs in [8,3]:
            rc,peak=dispatch(root,dict(c,max_jobs=jobs),IDS,launch,ok,dict.fromkeys(IDS,0))
            assert rc==0 and peak==8*jobs
            results['peak_'+str(jobs)]=peak
        rc,peak=dispatch(root,c,IDS,launch,lambda:(False,'test'),dict.fromkeys(IDS,0))
        assert rc==2 and peak==0
        rc,peak=dispatch(root,dict(c,max_jobs=1),IDS,launch,ok,dict.fromkeys(IDS,1))
        assert rc==1 and peak==8
        con=R.dbopen(root/'samples.sqlite')
        geom=dict(id='demo',capacity_mm3=2.,mouth_mm=1.,jump_Pa=1,seed_mm3=1.)
        parent=0
        rows=[]
        for k in range(1,11):
            row=dict(step=k,t=.1+.00025*k,age_ms=k*.25,dt_s=.00025,valid=1,attached=int(k<=2),
            d_mm=2.,axis=[],pool_mm3=1.,pit_mm3=k*.10,macro_kg=1e-12,film_kg=1e-14,axis_added_vapor_kg=0)
            rows.append(row)
            if k==5:R.append(con,parent,dict(row,pit_mm3=9.),b'fake')
            parent=R.append(con,parent,row,b'test')
        ordered=[pair[1] for pair in R.branch(con,parent)]
        assert ordered==rows
        a=summary(geom,ordered,1.)
        assert abs(a['V_ret_mm3']-.7)<1e-10 and abs(a['eta_min']-.15)<1e-10 and abs(a['t_d_ms']-.75)<1e-10
        assert summary(geom,ordered[:4],1.)['status']=='right_censored'
        assert summary(geom,ordered[:5],1.)['status']=='partial_tail'
        assert compare([a])['n_observed']==1
        fit=compare([dict(a,id=i,D_mm=i,D_d_mm=(1+i)**(1/3)) for i in range(1,9)])
        assert fit['leave_one_out_MAE_mm']<1e-10
        con.close()
        results.update(failure_stop=True,resource_guard=True,rollback=True,synthetic_event_test=True,physical_solutions=0)
    return results
if __name__=='__main__':
    with contextlib.redirect_stdout(io.StringIO()):test=check()
    print(json.dumps(test,indent=2))
