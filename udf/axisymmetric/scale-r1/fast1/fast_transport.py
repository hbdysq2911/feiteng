"""Fluent 25.1 RPC reductions. No state or solver fields cached across time steps."""
import json,re,time
def both(s):
    pair=s.scheme_eval.scheme_eval("(list (rpgetvar 'flow-time) (rpgetvar 'time-step))")
    return float(pair[0]),int(pair[1])

def stationary_register(sm):
    # Data reads often preserve the named field-value register. Never cache a cell list.
    original=sm.mark_register
    def mark(settings,name=sm.REGISTER,bounds=(0.5,1.5)):
        reg=settings.solution.cell_registers
        if name in reg.get_object_names():
            entry=reg[name]
            # Rewrite both bounds in one round trip and verify the complete selector.
            before=entry.get_state()
            def matches(obj):
                try:
                    t=obj['type'];f=t['field_value'];u=f['option'];b=u['in_range']
                    return (t['option']=='field-value' and f['field']==sm.FIELD and
                        f['derivative']['option']==f['scaling']['option']=='none' and
                        u['option']=='in-range' and (b['value1'],b['value2'])==bounds)
                except (KeyError,TypeError):return False
            if matches(before):
                entry.type.field_value.option.in_range.set_state(dict(value1=bounds[0],value2=bounds[1]))
                after=entry.get_state()
                if not matches(after):raise RuntimeError('Cell register readback mismatch')
                return after
        return original(settings,name,bounds)
    sm.mark_register=mark

def install(B,sm):
    import fast_amr,follow_interface as F
    fast_amr.install()
    sm.native_clock=F.native_clock=both
    stationary_register(sm)
    import native_readback as N
    old=B.native.demand
    def invoke(s,name):
        if name not in ('axis_drop_auto_status','axis_harness_sync',B.native.PREFIX+'_retime'):
            return old(s,name)
        command='/define/user-defined/execute-on-demand '+json.dumps(name+'::'+B.native.LIB)
        s.scheme_eval.scheme_eval('(ti-menu-load-string '+json.dumps(command)+')')
    proof={'axis_harness_sync':rb'\[AXIS-HARNESS-SYNC\] owner_faces=[1-9]\d* ',
           B.native.PREFIX+'_resume':rb'\[PM FINAL\][^\r\n]*RESUMED accepted t=\S+ step=\d+',
           'axis_drop_enable_auto':rb'\[ASC AUTO STATUS\][^\r\n]*enabled=1 '}
    init=B.launch_gui.open_manual
    path=[None]
    def opening(*args,**kw):
        path[0]=None
        solver,run,ready=init(*args,**kw)
        path[0]=run/'logs/fluent.trn'
        return solver,run,ready
    def checked(s,name):
        log=path[0]
        if log is None or name not in proof:return old(s,name)
        start=log.stat().st_size
        command='/define/user-defined/execute-on-demand '+json.dumps(name+'::'+B.native.LIB)
        s.scheme_eval.scheme_eval('(ti-menu-load-string '+json.dumps(command)+')')
        for _ in range(60):
            with log.open('rb') as f:
                f.seek(start);chunk=f.read()
            if re.search(proof[name],chunk):return
            time.sleep(.05)
        raise RuntimeError('No new Fluent receipt from '+name)
    B.launch_gui.open_manual=opening
    N.demand=F.demand=checked
    oldinvoke=invoke
    def with_trace(s,name):
        if name in proof:return checked(s,name)
        if name==B.native.PREFIX+'_step_trace_on':
            command='/define/user-defined/execute-on-demand '+json.dumps(name+'::'+B.native.LIB)
            return s.scheme_eval.scheme_eval('(ti-menu-load-string '+json.dumps(command)+')')
        return oldinvoke(s,name)
    invoke=with_trace
    B.native.read_clock=both
    B.native.demand=invoke

    # Same on-demand callbacks. Validate retime, clock, status and accepted-step receipts.
    original=B.segment
    def one(s,log,count,dt):
        if count!=1:return original(s,log,count,dt)
        calc=s.settings.solution.run_calculation
        panel=calc.transient_controls
        start=B.native.read_clock(s)
        pos=log.stat().st_size
        changed=abs(panel.time_step_size.get_state()-dt)>1e-14
        if changed:
            panel.time_step_size.set_state(dt)
            if abs(s.scheme_eval.scheme_eval("(rpgetvar 'physical-time-step)")-dt)>1e-14:
                raise RuntimeError("dt did not change")
            B.native.demand(s,B.native.PREFIX+"_retime")
            if B.native.read_clock(s)!=start:raise RuntimeError('Clock advanced on retime')
        if panel.time_step_count.get_state()!=1:
            panel.time_step_count.set_state(1)
            if panel.time_step_count.get_state()!=1:raise RuntimeError('Step count was not set')
        mark=time.perf_counter()
        try:calc.calculate()
        except Exception as exc:raise B.Reject('Calculate failed: '+str(exc)) from exc
        timer=time.perf_counter()-mark
        stop=B.native.read_clock(s)
        if calc.iterating() or stop[1]!=start[1]+1 or abs(stop[0]-start[0]-dt)>2e-12:raise B.Reject('Incomplete calculation window')
        B.native.demand(s,'axis_drop_auto_status')
        for _ in range(60):
            with log.open('rb') as f:
                f.seek(pos);text=f.read().decode('utf8','replace')
            text=text.rpartition('\n')[0]+'\n'
            if (f'last_checked_step={stop[1]} ' in text and
                re.search(r'\[DEPARTURE\] step='+str(stop[1])+r' [^\n]*cells01=\d+\r?\n',text)):break
            time.sleep(.05)
        else:raise B.Reject('Incomplete end-step receipt')
        if changed and not re.search(r'\[PM RETIME\] accepted=\S+/'+str(start[1])+r'\s',text):
            raise RuntimeError('Missing PM RETIME confirmation')
        info,watch=B.verify(text,start,stop,dt)
        info.update(start=start,end=stop,dt_s=dt,retimed=changed,solve_s=timer)
        return info,watch
    B.segment=one
