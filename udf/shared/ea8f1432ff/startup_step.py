"""Verified bubble-age time-step envelope for the Fluent native launcher."""
import json
from pathlib import Path

import h5py
import numpy as np

from native_readback import seconds, to_ticks
from seed_mesh import dense, face_ids, read_mesh

# Measured stages from re-nucleation through the 1.35-ms native run.
STAGES = ((to_ticks(22e-6), to_ticks(.125e-6)),
          (to_ticks(50e-6), to_ticks(.25e-6)),
          (to_ticks(408e-6), to_ticks(.5e-6)))
LATE_CAP = to_ticks(1e-6)
NAME = "tanasawa-physical-timestep"


def seed_clock(case, data, flow_time, resume):
    if not resume:
        return to_ticks(flow_time)
    mesh=read_mesh(case)
    faces=np.r_[face_ids(mesh,37),face_ids(mesh,40)]
    with h5py.File(data,"r") as handle:
        stamps=dense(handle["results/1/phase-1/faces/SV_UDM_I"],len(mesh.c0))[faces,47]
    if not len(stamps) or not np.all(np.isfinite(stamps)) or not np.all(stamps==stamps[0]):
        raise RuntimeError("The saved film faces do not share a valid seed clock")
    seed=to_ticks(stamps[0])
    if seed>to_ticks(flow_time):
        raise RuntimeError("The saved seed clock exceeds the flow time")
    return seed


def next_ticks(now, seed, requested):
    age=now-seed
    for end,cap in STAGES:
        if age<end:
            return min(requested,cap,end-age)
    return min(requested,LATE_CAP)


def planned_end(now, seed, requested, count):
    for _ in range(count):
        now+=next_ticks(now,seed,requested)
    return now


def switches(now, step, seed, requested):
    events=[]
    previous=next_ticks(now,seed,requested)
    # Jump across whole segments; add one shortened interval when a restart
    # or a user-entered ceiling does not align with a stage boundary.
    for end,cap in STAGES:
        boundary=seed+end
        if now>=boundary:
            continue
        dt=min(requested,cap)
        whole,tail=divmod(boundary-now,dt)
        if whole and tail and previous!=tail:
            events.append({"step":step+whole,"dt_s":seconds(tail)})
            previous=tail
        step+=whole+bool(tail)
        now=boundary
        following=next_ticks(now,seed,requested)
        if following!=previous:
            events.append({"step":step,"dt_s":seconds(following)})
            previous=following
    return events


def clear_timestep_commands(solver):
    """Discard bundled commands carried by a case from the earlier startup mode."""
    scheme = solver.scheme_eval.scheme_eval
    commands = solver.settings.solution.calculation_activity.execute_commands
    prefix = NAME + "-"
    names = [str(entry[0]) for entry in (scheme("(rpgetvar 'monitor/commands)") or [])
             if str(entry[0]).startswith(prefix)]
    for name in names:
        commands.delete(command_name=name)
    if names and any(str(entry[0]).startswith(prefix)
                     for entry in (scheme("(rpgetvar 'monitor/commands)") or [])):
        raise RuntimeError("A previous startup time-step command is still registered")
    return names


def configure_timestep(solver, run, plan, native):
    events=plan["switches"]
    if not events:
        return []
    directory=run
    header=("Name","Every","When","Command","Once?","Active?","At End?")
    rows=[header]
    expected={}
    for event in events:
        step=event["step"]
        filename=f"physical_timestep_{step}.jou"
        name=f"{NAME}-{step}"
        command=f"/file/read-journal {filename}"
        expected[name]=(step,"time-step",command,True,True,False)
        (directory/filename).write_text(
            f"/solve/set/time-step {event['dt_s']:.16g}\n"
            f'/define/user-defined/execute-on-demand "{native.PREFIX}_retime::{native.LIB}"\n',
            encoding="ascii",
        )
        rows.append((name,str(step),json.dumps("time-step"),json.dumps(command),"#t","#t","#f"))
    tsv=run/"physical_timestep.tsv"
    tsv.write_text("\n".join("\t".join(row) for row in rows)+"\n",encoding="ascii")
    solver.settings.solution.calculation_activity.execute_commands.import_(tsv_file_name=tsv.as_posix())
    state=solver.scheme_eval.scheme_eval("(rpgetvar 'monitor/commands)")
    actual={str(entry[0]):tuple(entry[1:7]) for entry in state if str(entry[0]) in expected}
    if actual!=expected:
        raise RuntimeError(f"Fluent time-step schedule is inactive: {actual!r}")
    return events
