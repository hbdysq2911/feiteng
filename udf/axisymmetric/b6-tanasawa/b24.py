"""Guarded single-pit runner. Use the package's own portable Python and model."""
from pathlib import Path
import argparse, copy, datetime, json, math, os, re, sys, time, traceback
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import launch_gui
from launch_gui import native
from native_readback import closure_readback, sample, to_ticks
import psutil
LEE=native.BUILD.startswith("LEE_")
class Reject(Exception): pass

def idle():
    names={"fluent.exe","fl2510.exe","fl_mpi2510.exe","cx2510.exe"}
    if any((p.info["name"] or "").lower() in names for p in psutil.process_iter(["name"])):
        raise RuntimeError("Existing Fluent process detected. No concurrent launch.")

def bind(s,run):
    if psutil.cpu_count()!=20 or psutil.cpu_count(logical=False)!=12 or "12700F" not in cpu_model():
        raise RuntimeError("Local binding is only verified on this i7-12700F")
    ranks=[p for p in psutil.process_iter(["name"]) if (p.info["name"] or "").lower()=="fl_mpi2510.exe"
           and Path(p.cwd()).resolve()==run.resolve()]
    if len(ranks)!=4: raise RuntimeError("Cannot identify four owned ranks")
    result=[]
    for i,p in enumerate(sorted(ranks,key=lambda p:p.pid)):
        mask=[2*i,2*i+1]
        p.cpu_affinity(mask)
        if p.cpu_affinity()!=mask: raise RuntimeError("Affinity differs")
        result.append(dict(pid=p.pid,cpu=mask))
    return result

def cpu_model():
    import winreg
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as k:
        return winreg.QueryValueEx(k,"ProcessorNameString")[0]

def records(content,tag):
    return [dict(re.findall(r"\b(\w+)=([-\d.eE+]+)",line))
            for line in re.findall(r"\["+re.escape(tag)+r"\] ([^\r\n]+)",content)]

def num(d,key):
    x=float(d[key])
    if not math.isfinite(x): raise Reject("Nonfinite "+key)
    return x

def verify(text,start,stop,dt):
    expected=list(range(start[1]+1,stop[1]+1))
    # Fluent repeats the preceding converged iteration at the head of the
    # next calculate() transcript. Require a *new final* converged row.
    chunks=text.split("[PM-ACCEPTED-SOURCE]")
    if len(chunks)!=len(expected)+1: raise Reject("Missing source receipt")
    for block in chunks[:-1]:
        conv=re.findall(r"!\s*(\d+)\s+solution is converged",block)
        it=re.findall(r"(?m)^[ \t]*(\d+)[ \t]+[-+.\d]+[eE][+-]\d+\s+",block)
        if len(it)<2 or int(it[-1])<=int(it[0]) or not conv or conv[-1]!=it[-1]:
            raise Reject("Last new iteration is not confirmed converged")
    if re.search(r"ASC AUTO SKIPPED|Collective stop|Error at Node|floating point exception|Divergence detected",text,re.I):
        raise Reject("Solver reported a fault")
    sources=records(text,"PM-ACCEPTED-SOURCE")
    limits=records(text,"PM-ACCEPTED-DT")
    watch=records(text,"DEPARTURE")
    for rows in (sources,limits,watch):
        if [int(r["step"]) for r in rows]!=expected: raise RuntimeError("Missing or repeated accepted-step diagnostics")
    if not re.search(r"enabled=1 last_checked_step="+str(stop[1])+r"\s",text):
        raise RuntimeError("No final axis-check receipt")
    result=dict(macro_kg=0.,film_kg=0.,co_source=0.,p_min=math.inf,steps=len(expected))
    for i,(s,d,w) in enumerate(zip(sources,limits,watch),1):
        exact=start[0]+i*dt
        if abs(num(s,"time_s")-exact)>2e-12 or abs(num(s,"dt_s")-dt)>1e-14 or abs(num(w,"time")-exact)>2e-12:
            raise Reject("Step time mismatch")
        result["macro_kg"]+=(num(s,"evap")-num(s,"cond"))*dt
        # Opposite-signed facets in one receiver are netted before Fluent
        # consumes the source. Gross positive and negative totals can differ.
        applied=num(s,"evap")-num(s,"cond")
        raw=num(s,"raw_evap")-num(s,"raw_cond")
        if abs(applied-raw)>1.e-22+1.e-10*(num(s,"raw_evap")+num(s,"raw_cond")):
            raise Reject("Applied macro rate differs from raw rate")
        result["film_kg"]+=num(s,"film")*dt
        result["co_source"]=max(result["co_source"],num(d,"joint_raw_Co"))
        result["p_min"]=min(result["p_min"],num(d,"pabs_min_Pa"))
    if result["p_min"]<=0: raise Reject("Nonpositive absolute pressure")
    result["co_flow"]=max(map(float,re.findall(r"Global Courant Number.*?:\s*([.\dEe+-]+)",text)),default=None)
    return result,watch

def watch_update(state,rows):
    for row in rows:
        if int(row["valid"]) and int(row["attached"]): state["attached"]=True
        if int(row["valid"]) and not int(row["attached"]) and state["attached"]:
            state["free"].append([int(row["step"]),num(row,"time"),num(row,"diameter50_mm")])
            if len(state["free"])==3 and not state["event"]: state["event"]=list(state["free"])
        else:
            state["free"]=[]

def next_dt(info,dt,lo,hi):
    # Engineering screen only. Source Co is not the explicit VOF subcycle target.
    factor=min(1.2,0.45/max(info["co_source"],1e-12))
    if info["co_flow"] is not None: factor=min(factor,1.0/max(info["co_flow"],1e-12))
    if 0.9<factor<1.1: factor=1.
    return min(hi,max(lo,round(dt*factor,12)))

def setup(s,fast):
    ev=s.scheme_eval.scheme_eval
    ends=" ".join('"'+name+'::'+native.LIB+'"' for name in (*native.END_HOOKS,"departure_watch_end"))
    ev(f"(rpsetvar 'udf/execute-at-end-fcns (list {ends}))")
    if fast:
        ctrl=s.settings.solution.controls.under_relaxation
        for key,value in (("pressure",.6),("mom",.7),("temperature",.5)):
            ctrl[key].set_state(value)
            if not math.isclose(ctrl[key].get_state(),value): raise RuntimeError("PISO relaxation not set")
    native.demand(s,native.PREFIX+"_step_trace_on")

def segment(s,log,count,dt):
    calc=s.settings.solution.run_calculation
    panel=calc.transient_controls
    start=native.read_clock(s)
    pos=log.stat().st_size
    changed=abs(panel.time_step_size.get_state()-dt)>1e-14
    if changed:
        panel.time_step_size.set_state(dt)
        if abs(s.scheme_eval.scheme_eval("(rpgetvar 'physical-time-step)")-dt)>1e-14:
            raise RuntimeError("dt did not change")
        native.demand(s,native.PREFIX+"_retime")
        if native.read_clock(s)!=start: raise RuntimeError("Clock advanced on retime")
    panel.time_step_count.set_state(count)
    if panel.time_step_count.get_state()!=count: raise RuntimeError("Step count was not set")
    mark=time.perf_counter()
    try: calc.calculate()
    except Exception as exc: raise Reject("Calculate failed: "+str(exc)) from exc
    timer=time.perf_counter()-mark
    stop=native.read_clock(s)
    if calc.iterating() or stop[1]!=start[1]+count or abs(stop[0]-start[0]-dt*count)>2e-12:
        raise Reject("Incomplete calculation window")
    native.demand(s,"axis_drop_auto_status")
    for _ in range(20):
        with log.open("rb") as f:
            f.seek(pos)
            text=f.read().decode("utf8","replace")
        if f"last_checked_step={stop[1]} " in text: break
        time.sleep(.05)
    if changed and not re.search(r"\[PM RETIME\] accepted=\S+/"+str(start[1])+r"\s",text):
        raise RuntimeError("Missing PM RETIME confirmation")
    info,watch=verify(text,start,stop,dt)
    info.update(start=start,end=stop,dt_s=dt,retimed=changed,solve_s=timer)
    return info,watch

def options():
    ap=argparse.ArgumentParser(description="Bounded Fluent blocks. Default is the packaged start and PISO.")
    ap.add_argument("--resume",type=Path,help="Matching accepted .cas.h5, with adjacent .dat.h5")
    ap.add_argument("--local",action="store_true",help="4 physical P cores, i7-12700F workstation only")
    ap.add_argument("--fast-piso",action="store_true",help="Test 0.6 / 0.7 / 0.5. Unqualified for a full cycle.")
    ap.add_argument("--adaptive",action="store_true",default=True,help="Always on in B6")
    ap.add_argument("--us",type=float,help="Initial step in microseconds")
    ap.add_argument("--min-us",type=float,default=.003906)
    ap.add_argument("--max-us",type=float,help="Defaults to initial. Explicit upper bound for adaptive mode")
    ap.add_argument("--steps",type=int,default=16)
    ap.add_argument("--block",type=int,default=1)
    ap.add_argument("--save",type=int,default=100)
    ap.add_argument("--retries",type=int,default=3,help="Rollback with smaller dt and original relaxation")
    ap.add_argument("--source-limit",type=float,default=.9,help="Reject the entire candidate time step above this source Co")
    ap.add_argument("--minutes",type=float,default=50,help="Soft dispatch budget. Finish active block and save.")
    a=ap.parse_args()
    if not (1<=a.steps and a.block==1 and 1<=a.save and 0<=a.retries<=3 and 0<a.minutes<=1440 and math.isfinite(a.source_limit) and 0<a.source_limit<=1):
        ap.error("Check steps, block, save, retries and minutes")
    if a.resume:
        a.resume=a.resume.resolve(strict=True)
        closure_readback(a.resume,"tanasawa-ml")
    return a

def main():
    a=options()
    cfg=native.load_json(ROOT/"config.json")
    us=a.us if a.us is not None else cfg["time_step_s"]*1e6
    cap=a.max_us if a.max_us is not None else us
    if not (0<a.min_us<=us<=cap<=2): raise ValueError("Require 0 < min <= initial <= max <= 2 us")
    if min(round(v*1e6) for v in (a.min_us,cap,us))<1: raise ValueError("Minimum 1 ps")
    lo,dt,hi=[round(v*1e6)*1e-12 for v in (a.min_us,us,cap)]
    if a.local:
        if "12700F" not in cpu_model(): raise RuntimeError("Use --local only on the matching host")
        cfg["solver_processes"]=4
    idle()
    out=ROOT/"solver"/"runs"/("b6_"+datetime.datetime.now().strftime("%Y%m%d_%H%M%S_%f"))
    out.mkdir(parents=True,exist_ok=False)
    print("Work:",out,flush=True)
    t0=time.perf_counter()
    record=dict(build=native.BUILD,settings={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},
                saved=str(a.resume) if a.resume else None,archived_steps=0,attempts=[],status="opening")
    def publish(status):
        record.update(status=status,wall_s=time.perf_counter()-t0)
        native.write_json(out/"b24_result.json",record)
    archive=a.resume
    state=dict(attached=False,free=[],event=None)
    saved_state=copy.deepcopy(state)
    done=0
    fast=a.fast_piso
    publish("opening")
    for attempt in range(a.retries+1):
        if time.perf_counter()-t0>=a.minutes*60: publish("budget"); break
        idle()
        session=None
        logbook=dict(attempt=attempt,from_case=str(archive),fast=fast,base_steps=done,blocks=[])
        record["attempts"].append(logbook)
        try:
            cfg.update(time_step_s=dt,steps=min(a.block,a.steps-done),checkpoint_every_steps=0)
            config=out/f"attempt_{attempt}.json"
            native.write_json(config,cfg)
            session,run,ready=launch_gui.open_manual(config,archive,ui_mode="no_gui",on_launch=bind if a.local else None)
            logbook.update(run=str(run),initial=native.read_clock(session))
            setup(session,fast)
            log=run/"logs"/"fluent.trn"
            startup=records(log.read_text(encoding="utf8",errors="replace"),"DEPARTURE")
            if startup and startup[-1].get("attached")=="1" and startup[-1].get("valid")=="1": state["attached"]=True
            if not archive:
                archive=Path(ready["seeded_case"])
                closure_readback(archive,ready["profile"])
                record["saved"]=str(archive)
            publish("running")
            while done<a.steps:
                n=min(a.block,a.steps-done,a.save-(done%a.save))
                if state["free"]: n=min(n,max(1,3-len(state["free"])))
                info,watch=segment(session,log,n,dt)
                if a.source_limit and info["co_source"]>a.source_limit:
                    logbook["rejected_block"]=info
                    raise Reject(f"Raw source Co {info['co_source']:.6g} above configured limit {a.source_limit}")
                done+=n
                watch_update(state,watch)
                logbook["blocks"].append(info)
                print(f"step {info['end'][1]} dt {dt*1e6:.6g} us solve {info['solve_s']:.3f}s source-Co {info['co_source']:.4g}",flush=True)
                budget=(time.perf_counter()-t0+info["solve_s"]+5>=a.minutes*60)
                finish="detachment_observed" if state["event"] else ("completed" if done==a.steps else ("budget" if budget else ""))
                if finish or done%a.save==0:
                    now,step=info["end"]
                    snap=sample(session,run/f"checkpoints/b24_{step:09d}.cas.h5",step,to_ticks(now))
                    readback=closure_readback(snap,ready["profile"])
                    archive=snap
                    saved_state=copy.deepcopy(state)
                    record.update(saved=str(snap),archived_steps=done,watch=saved_state,readback=readback)
                    info["saved"]=str(snap)
                publish(finish or "running")
                if finish:
                    print(finish,archive,flush=True)
                    return 0
                if a.adaptive: dt=next_dt(info,dt,lo,hi)
        except Reject as exc:
            logbook.update(rejected=repr(exc),rollback=record["saved"])
            if not archive or attempt==a.retries or dt<=lo+1e-15:
                publish("rejected")
                raise
            done=record["archived_steps"]
            state=copy.deepcopy(saved_state)
            fast=False
            dt=max(lo,round(.5*dt,12))
            hi=dt
            publish("rollback")
        except BaseException as exc:
            logbook.update(failure=repr(exc),trace=traceback.format_exc())
            publish("failed")
            raise
        finally:
            if session is not None:
                session.exit(timeout=20,timeout_force=True,wait=12)
                publish(record["status"])
    return 0 if record["status"]=="budget" else 2

if __name__=="__main__": sys.exit(main())

