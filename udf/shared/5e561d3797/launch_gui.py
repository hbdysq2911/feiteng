"""Open Fluent with the axisymmetric local-heat Tanasawa case paused for manual calculation."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import sys
import traceback

ROOT = Path(__file__).resolve().parent
SOLVER = ROOT / "solver"
SYNC = "tanasawa-checkpoint-wall-sync"
sys.path.insert(0, str(SOLVER))

import run_portable as native
from startup_step import clear_timestep_commands


def local_restart(case):
    if case is None:
        return None
    case = case.resolve(strict=True)
    if not case.name.endswith(".cas.h5"):
        raise ValueError("Select an accepted .cas.h5 file with its matching .dat.h5")
    data = case.with_name(case.name.removesuffix(".cas.h5") + ".dat.h5")
    if not data.is_file():
        raise FileNotFoundError(data)
    if case.is_relative_to(SOLVER):
        return case
    key = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_%fZ")
    target = SOLVER / "restarts" / key
    target.mkdir(parents=True)
    sources = {}
    for original in (case, data):
        copied = target / original.name
        shutil.copy2(original, copied)
        digest = native.sha(original)
        if native.sha(copied) != digest:
            raise RuntimeError(f"Restart copy failed SHA256 verification: {original}")
        sources[original.name] = {"path": str(original), "sha256": digest}
    native.write_json(target / "source_manifest.json", sources)
    return target / case.name


def setup_checkpoint_sync(solver, directory, every):
    settings = solver.settings
    commands = settings.solution.calculation_activity.execute_commands
    ev = solver.scheme_eval.scheme_eval
    managed = {SYNC, "tanasawa-exterior-amr"}
    existing = ev("(rpgetvar 'monitor/commands)") or ()
    for entry in existing:
        name = str(entry[0])
        if name in managed:
            commands.delete(command_name=name)
    if every:
        # Direct Fluent command keeps the checkpoint path independent of the GUI's current directory.
        command = f'/define/user-defined/execute-on-demand "axis_harness_sync::{native.LIB}"'
        payload = ("Name", "Every", "When", "Command", "Once?", "Active?", "At End?")
        action = (SYNC, str(every), json.dumps("time-step"), json.dumps(command), "#f", "#t", "#f")
        schedule = directory / "diagnostics" / "autosave_wall_sync.tsv"
        schedule.write_text("\t".join(payload) + "\n" + "\t".join(action) + "\n", encoding="ascii")
        commands.import_(tsv_file_name=schedule.as_posix())
        expected = [(SYNC, every, "time-step", command, False, True, False)]
    else:
        expected = []
    observed = [(str(name), every, when, command.replace("{quote}", '"'), once, active, at_end)
                for name, every, when, command, once, active, at_end, *_
                in (ev("(rpgetvar 'monitor/commands)") or ())]
    if observed != expected:
        raise RuntimeError(f"Unplanned Fluent execute commands at manual handoff: {observed}")
    return observed


def open_manual(config, resume=None, fluent=None, *, ui_mode="gui", on_launch=None, prepare_only=False):
    configuration = native.load_json(config)
    if configuration.get("enable_axis_cleanup") is not True:
        raise ValueError("This package requires enable_axis_cleanup=true")
    args = ["--config", str(config.resolve()), "--profile", "tanasawa-ml",
            "--closure", "local_tanasawa", "--udf-library", "ml_tana_axi"]
    if resume:
        args.extend(["--resume", str(local_restart(resume))])
    if fluent:
        args.extend(["--fluent", str(fluent)])
    if prepare_only:
        args.append("--prepare-only")
    parsed = native.arguments(args)
    parsed.vof_before_flow = True
    solver, directory, prepared = native.open_prepared(parsed, ui_mode=ui_mode, controlled=True, on_launch=on_launch)
    if solver is None:
        return solver, directory, prepared
    receipt = directory / "diagnostics" / "manual_ready.json"
    try:
        methods = solver.settings.solution.methods
        schemes = methods.spatial_discretization.discretization_scheme
        pressure = native.set_choice(schemes["pressure"], {"modifiedbodyforceweighted"})
        vof = native.set_choice(schemes["mp"], {"compressive"})
        rhie_chow = methods.multiphase_numerics.advanced_stability_controls.p_v_coupling.rhie_chow_flux.low_order_rhie_chow
        rhie_chow.set_state(True)
        methods.p_v_coupling.neighbor_correction_itr_count.set_state(2)
        continuity = solver.settings.solution.monitor.residual.equations["continuity"].absolute_criteria
        continuity.set_state(1e-4)
        if rhie_chow.get_state() is not True or methods.p_v_coupling.neighbor_correction_itr_count.get_state() != 2:
            raise RuntimeError("Fluent did not retain the verified pressure/velocity settings")
        cleared = clear_timestep_commands(solver)
        observed = setup_checkpoint_sync(solver, directory, prepared["effective"]["autosave_every"])
        calc = solver.settings.solution.run_calculation
        transient = calc.transient_controls
        now, step = native.read_clock(solver)
        if calc.iterating() or (now, step) != (prepared["start_time_s"], prepared["start_step"]):
            raise RuntimeError("The Fluent physical clock advanced before manual handoff")
        if transient.type.get_state().lower() != "fixed":
            raise RuntimeError("The Fluent Calculation panel is not in Fixed mode")
        prepared.update(status="READY_FOR_MANUAL_RUN", native_amr=False,
                        timestep_commands_removed=cleared, remaining_execute_commands=observed,
                        pressure_scheme=pressure, vof_scheme=vof, axis_cleanup_enabled=True,
                        continuity_criterion=continuity.get_state())
        native.write_json(receipt, prepared)
        return solver, directory, prepared
    except Exception as error:
        native.write_json(receipt, {"status": "FAILED", "error": repr(error)})
        solver.exit(timeout=20, timeout_force=True)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT/"config.json")
    parser.add_argument("--resume", type=Path)
    parser.add_argument("--fluent", type=Path)
    args = parser.parse_args()
    try:
        _, directory, result = open_manual(args.config, args.resume, args.fluent)
        print(f"Fluent is paused at {result['start_time_s']:.9f} s, step {result['start_step']}.", flush=True)
        print("Run Calculation: enter Time Step Size and Number of Time Steps, then click Calculate.", flush=True)
        print(f"Run folder: {directory}", flush=True)
        return 0
    except Exception:
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
