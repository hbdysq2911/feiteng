"""Prepare a Fluent GUI or run a short check of in-solver mesh adaptation."""
import argparse
import json
from pathlib import Path
import sys
import time

import run_portable as native
from native_readback import sample, seconds, to_ticks, closure_readback
from seed_mesh import REGISTER, mark_register, set_choice
from follow_interface import measure_interface
from startup_step import (
    clear_timestep_commands, configure_timestep, journal_command, next_ticks,
    planned_end, seed_clock, stored_fluent_command, switches,
)

NAME = "lee-exterior-amr"
CHECKPOINT_SYNC = "lee-checkpoint-wall-sync"
COARSEN_REGISTER = "pmf_coarsen_far"

def configure(solver, run, levels, *, every=2, coarsen=True, checkpoint_every=0):
    settings = solver.settings
    adapt = settings.mesh.adapt
    set_choice(adapt.set.adaption_method, "hanging-node")
    adapt.set.maximum_refinement_level.set_state(levels)
    adapt.geometry.reconstruct_geometry.set_state(False)
    mark_register(settings)
    adapt.manual_refinement_criteria.set_state(REGISTER)
    coarse_criterion = "none"
    if coarsen:
        mark_register(settings, COARSEN_REGISTER, (1.75, 2.25))
        coarse_criterion = COARSEN_REGISTER
    adapt.manual_coarsening_criteria.set_state(coarse_criterion)
    if adapt.manual_coarsening_criteria.get_state() != coarse_criterion:
        raise RuntimeError("Fluent did not apply the requested coarsening criterion")
    journal = run / "exterior_amr.jou"
    prefix = native.PREFIX
    lib = native.LIB
    journal.write_text(
        "/define/user-defined/execute-on-demand " + json.dumps(f"{prefix}_amr_begin::{lib}") + chr(10)
        + "/mesh/adapt/adapt-mesh" + chr(10)
        + "/define/user-defined/execute-on-demand " + json.dumps(f"{prefix}_amr_rebind::{lib}") + chr(10),
        encoding="ascii",
    )
    command = journal_command(journal)
    commands=settings.solution.calculation_activity.execute_commands
    incoming=run/"native_schedule.tsv"
    header = ("Name","Every","When","Command","Once?","Active?","At End?")
    actions=[(NAME,every,command)]
    if checkpoint_every:
        sync_journal=run/"sync_wall_checkpoint.jou"
        sync_journal.write_text(
            "/define/user-defined/execute-on-demand "+json.dumps(f"axis_harness_sync::{lib}")+"\n",
            encoding="ascii",
        )
        actions.append((CHECKPOINT_SYNC,checkpoint_every,journal_command(sync_journal)))
    ev=solver.scheme_eval.scheme_eval
    managed={NAME,CHECKPOINT_SYNC,"tanasawa-exterior-amr","tanasawa-checkpoint-wall-sync"}
    for item in ev("(rpgetvar 'monitor/commands)") or ():
        if str(item[0]) in managed:
            commands.delete(command_name=str(item[0]))
    rows=[header]+[(name,str(every),json.dumps("time-step"),json.dumps(cmd,ensure_ascii=False),"#f","#t","#f")
                   for name,every,cmd in actions]
    incoming.write_text("".join(chr(9).join(row)+chr(10) for row in rows),encoding="utf-8")
    commands.import_(tsv_file_name=incoming.as_posix())
    receipt=run/"diagnostics"/"execute_commands.json"
    state=ev("(rpgetvar 'monitor/commands)")
    registered=[(str(item[0]),item[1],item[2],stored_fluent_command(item[3]),*item[4:7])
                for item in state if str(item[0]) in managed]
    expected=[(name,every,"time-step",cmd,False,True,False)
              for name,every,cmd in actions]
    if registered!=expected:
        raise RuntimeError(f"Native AMR and checkpoint exchange order differs from {expected!r}: {registered!r}")
    native.write_json(receipt,{"name":NAME,"every":every,"unit":"time-step","active":True,
                               "command":command,"journal":str(journal),
                               "refinement_register":REGISTER,"coarsening_register":coarse_criterion,
                               "checkpoint_wall_exchange_every":checkpoint_every,
                               "native_order":registered})
    print("Fluent schedule readback",state,flush=True)
    return receipt

