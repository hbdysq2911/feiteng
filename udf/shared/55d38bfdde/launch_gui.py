"""Open Fluent with the unweighted axisymmetric adaptive Lee case paused for manual calculation."""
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


def open_manual(config, resume=None, fluent=None, *, ui_mode="gui", on_launch=None, prepare_only=False, profile="adaptive-lee", amr=True):
    configuration = native.load_json(config)
    if configuration.get("enable_axis_cleanup") is not True:
        raise ValueError("This package requires enable_axis_cleanup=true")
    args = ["--config", str(config.resolve()), "--profile", profile,
            "--closure", "local_tanasawa" if profile=="reference" else "adaptive_lee"]
    if resume:
        # Refuse mismatched saved model histories before starting Fluent.
        from native_readback import closure_readback
        closure_readback(Path(resume), profile)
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
        observed=None
        if profile=="adaptive-lee":
            trace=(directory/"logs"/"fluent.trn").read_text(encoding="utf-8",errors="replace")
            if "[PM-LEE-BUILD] diag=4 weight=OFF mode=adaptive_lee" not in trace or "signature=27131 fixture=0" not in trace or "[ASC AUTO STATUS]" not in trace or "enabled=1" not in trace:
                raise RuntimeError("Adaptive Lee library or cleanup readback missing")
        if amr:
            from amr_schedule import configure
            native.demand(solver,native.PREFIX+"_amr_mark")
            observed=native.load_json(configure(solver,directory,prepared["effective"]["refinement_levels"],
                every=configuration.get("amr_every_steps",2),checkpoint_every=prepared["effective"]["autosave_every"]))
        elif prepared["effective"]["autosave_every"]:
            raise ValueError("Grid control runs require explicit snapshots")
        calc = solver.settings.solution.run_calculation
        transient = calc.transient_controls
        now, step = native.read_clock(solver)
        if calc.iterating() or (now, step) != (prepared["start_time_s"], prepared["start_step"]):
            raise RuntimeError("The Fluent physical clock advanced before manual handoff")
        if transient.type.get_state().lower() != "fixed":
            raise RuntimeError("The Fluent Calculation panel is not in Fixed mode")
        prepared.update(status="READY_FOR_MANUAL_RUN", native_amr=amr,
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
