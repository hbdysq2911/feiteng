"""Open the prepared Lee case in the Fluent 2025 R1 desktop."""
from datetime import datetime, timezone
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
import time
import traceback

from model_profiles import PROFILES, UDM_COUNT, compile_definitions, history_signature
from portable_case import RUN_TOKEN, clock, prepare_at_run

ROOT = Path(__file__).resolve().parent
LIB = "ml_tana_axi"
PREFIX = "pmf_tanasawa_axi"
BUILD = "LEE_SEED_SURFACE_IG_B24_20261218"
END_HOOKS = (
    PREFIX+"_commit",
)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, record):
    pending=path.with_suffix(".tmp")
    pending.write_text(json.dumps(record,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    os.replace(pending,path)


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def safe_relative(name):
    path=(ROOT/name).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError(f"Case/data and package files must stay inside {ROOT}")
    return path


def verify_inputs():
    for name,expected in load_json(ROOT/"inputs_sha256.json").items():
        path=safe_relative(name)
        if sha(path)!=expected:
            raise RuntimeError(f"Package input SHA256 differs: {name}")


def find_fluent(override):
    suffix=Path("fluent/ntbin/win64/fluent.exe")
    from_env=[Path(os.environ["AWP_ROOT251"])/suffix] if os.environ.get("AWP_ROOT251") else []
    locations=[Path(os.environ["ProgramFiles"])/"ANSYS Inc/v251"/suffix] if os.environ.get("ProgramFiles") else []
    candidates=[Path(override)] if override else from_env+locations
    for path in candidates:
        if path.is_file():
            return path.resolve()
    raise FileNotFoundError("Fluent 2025 R1 not found. Set fluent_exe in config.json.")


def arguments(argv=None, *, parents=()):
    parser=argparse.ArgumentParser(description=__doc__, parents=parents)
    parser.add_argument("--config", type=Path, default=ROOT/"config.json")
    parser.add_argument("--fluent", help="Override the installed fluent.exe path")
    parser.add_argument("--ranks", type=int, help="Override the number of compute ranks")
    parser.add_argument("--profile",choices=PROFILES,default="adaptive-lee",
                        help="Select the matching compiled closure and wall-film model")
    parser.add_argument("--udf-library", help="Use a rebuilt ml_tana_axi directory inside this package")
    parser.add_argument("--resume", help="Path inside the package to a new-version accepted .cas.h5")
    parser.add_argument("--refine-seed-contact", action="store_true",
                        help="Allow two-level contact-zone refinement before initializing wall-film history")
    parser.add_argument("--seed-base-mesh", action="store_true",
                        help="Retain the preheat grid when initializing the seed")
    parser.add_argument("--inherit-seed-temperature", action="store_true",
                        help="Keep preheat temperatures inside the inserted vapor for comparison")
    parser.add_argument("--adapt", action="store_true", help="Refine the interface before a same-run continuation")
    parser.add_argument("--closure", choices=("probes", "adaptive_lee", "local_tanasawa", "local_stefan"),
                        default="adaptive_lee", help="Select the macroscopic closure at an accepted state")
    frozen = parser.add_mutually_exclusive_group()
    frozen.add_argument("--frozen-probe-audit", action="store_true",
                        help="Read a checkpoint and report pure probe coverage without time marching")
    frozen.add_argument("--frozen-closure-audit", action="store_true",
                        help="Compare closures on a checkpoint without advancing time")
    parser.add_argument("--prepare-only", action="store_true", help="Write the private input pair without opening Fluent")
    return parser.parse_args(argv)


def configuration(args):
    file=args.config if args.config.is_absolute() else ROOT/args.config
    config=load_json(file)
    ranks=args.ranks if args.ranks is not None else config["solver_processes"]
    values={"ranks":ranks,"steps":config["steps"],"max_iter":config["max_inner_iterations"],
            "dt":config["time_step_s"],"autosave_every":config["checkpoint_every_steps"]}
    for name in ("ranks","steps","max_iter"):
        if type(values[name]) is not int or values[name]<1:
            raise ValueError(f"Positive integer required for {name}")
    if type(values["autosave_every"]) is not int or values["autosave_every"]<0:
        raise ValueError("checkpoint_every_steps must be a nonnegative integer")
    if type(values["dt"]) not in (int,float) or not math.isfinite(values["dt"]) or values["dt"]<=0:
        raise ValueError("time_step_s must be a positive finite number")
    if type(config["enable_axis_cleanup"]) is not bool:
        raise ValueError("enable_axis_cleanup must be true or false")
    levels=config.get("refinement_levels",2)
    if type(levels) is not int or levels not in (2,3):
        raise ValueError("refinement_levels must be 2 or 3")
    values["refinement_levels"]=levels
    return config,values


def set_choice(control, accepted_names):
    normalized=lambda value: re.sub(r"[^a-z]", "", value.casefold())
    choices=control.allowed_values()
    matching=[item for item in choices if normalized(item) in accepted_names]
    if len(matching)!=1:
        raise RuntimeError(f"Cannot identify requested Fluent option from {choices}")
    control.set_state(matching[0])
    if control.get_state()!=matching[0]:
        raise RuntimeError(f"Fluent did not apply {matching[0]}")
    return matching[0]


def enable_autosave(settings, run, spacing, ev):
    # Start from no previously remembered output route.
    for name in ("autosave/flow-time-freq/data","autosave/frequency/data"):
        ev(f"(rpsetvar '{name} 0)")
    if not spacing:
        return {"every_steps":0}
    target=settings.file.auto_save
    target.root_name.set_state((run/"checkpoints"/"accepted").as_posix())
    target.retain_most_recent_files.set_state(False)
    frequency=target.save_data_file_every
    set_choice(frequency.frequency_type, {"timestep","timesteps"})
    suffix=set_choice(target.append_file_name_with.file_suffix_type, {"timestep","timestepping"})
    case_state=set_choice(target.case_frequency, {"eachtime","everytime","always"})
    target.data_frequency.set_state(spacing)
    if int(ev("(rpgetvar 'autosave/frequency/data)"))!=spacing:
        raise RuntimeError("Fluent did not apply the autosave increment")
    return {"every_steps":spacing,"case_frequency":case_state,"suffix":suffix,
            "root":str(run/"checkpoints"/"accepted")}


def demand(solver,name):
    udf=solver.tui.define.user_defined
    udf.execute_on_demand(json.dumps(f"{name}::{LIB}"))


def read_clock(solver):
    ev=solver.scheme_eval.scheme_eval
    return float(ev("(rpgetvar 'flow-time)")),int(ev("(rpgetvar 'time-step)"))


def selected_library(args):
    index=ROOT/"udf/build_index.json"
    if args.udf_library:
        library=safe_relative(args.udf_library)
    else:
        available=load_json(index) if index.is_file() else {}
        if args.profile not in available:
            raise RuntimeError(f"Build profile {args.profile} first with BUILD_UDF.cmd --profile {args.profile}")
        library=safe_relative(available[args.profile])
    if library.name!=LIB:
        raise ValueError(f"Library directory must keep the basename {LIB}")
    manifest=load_json(library/"build_receipt.json")
    if (manifest["profile"]!=args.profile or manifest["definitions"]!=compile_definitions(args.profile)):
        raise RuntimeError("The selected library was compiled for a different model profile")
    for name,expected in manifest["source_sha256"].items():
        if sha(library/"src"/name)!=expected or sha(ROOT/"udf/source"/name)!=expected:
            raise RuntimeError(f"Rebuild the selected profile after changing UDF source {name}")
    for mode,expected in manifest["dll_sha256"].items():
        if sha(library/"win64"/mode/"libudf.dll")!=expected:
            raise RuntimeError(f"Compiled Fluent DLL failed verification for {mode}")
    return library,manifest


def allocate_udm(ev, udf, *, resume):
    readback=int(ev("(rpgetvar 'udm/n-udm)"))
    if readback!=UDM_COUNT and not resume:
        udf.user_defined_memory(UDM_COUNT)
        readback=int(ev("(rpgetvar 'udm/n-udm)"))
    if readback!=UDM_COUNT:
        raise RuntimeError(f"Interface-heat UDF requires {UDM_COUNT} global UDMs; got {readback}")



def vapor_eos(settings,ev):
    density=settings.setup.materials.fluid["water-vapor"].density
    if density.option.get_state()!="ideal-gas":
        density.option.set_state("ideal-gas")
    assert density.option.get_state()=="ideal-gas", density.get_state()
    op=float(ev("(rpgetvar 'operating-pressure)"))
    if abs(op-101325.)>1.e-6:raise RuntimeError("Unexpected operating pressure")
    print("Seed-surface pressure coupling: water-vapor ideal-gas",op,flush=True)
    return {"water-vapor":"ideal-gas","operating_pressure":op,"mw":18.01534}

def seed_eos_data(old,run):
    """Only a new seed copy. Restart densities always come from the accepted CFF."""
    import shutil, h5py, numpy as np
    from seed_mesh import dense, section
    dest=run/'seed_refined/ideal_seed.dat.h5'
    if dest.exists():raise FileExistsError(dest)
    shutil.copyfile(old,dest)
    with h5py.File(dest,"r+") as f:
        mix=f['results/1/phase-1/cells'];vap=f['results/1/phase-3/cells'];liq=f['results/1/phase-2/cells']
        n=max(section(chunk)[1] for chunk in mix['SV_T'].values())
        def get(g,k):return dense(g[k],n).ravel()
        a=get(vap,'SV_VOF');fluid=np.isfinite(a)
        T=get(mix,'SV_T');P=get(mix,'SV_P')+101325.
        rv=P*18.01534/(8314.462618*T)
        rho=(1-a)*get(liq,'SV_DENSITY')+a*rv
        if not np.all(np.isfinite(rho[fluid])&(rv[fluid]>0)&(rho[fluid]>0)):raise RuntimeError("Bad seed state")
        for group,values in [(vap,rv),(mix,rho)]:
            for k in ['SV_DENSITY','SV_DENSITY_M1','SV_DENSITY_M2']:
                if k not in group:
                    if k.endswith('M2'):continue
                    raise RuntimeError(k)
                for block in group[k].values():
                    i,j=section(block);mask=fluid[i:j];z=block[()]
                    z.ravel()[mask]=values[i:j][mask];block[...]=z
    return dest


def checked_import(case, data, target, profile, closure):
    """Validate immutable input and emit an index keyed, one-shot replay table."""
    import h5py
    import numpy as np
    from seed_mesh import read_mesh, dense, face_ids
    if profile!='adaptive-lee' or closure!='adaptive_lee':
        raise ValueError('CFF replay requires the unweighted adaptive Lee B film profile')
    t,step=clock(data)
    mesh=read_mesh(case)
    fl=mesh.fluid
    if (len(fl)!=34925 or np.count_nonzero(fl)!=28031 or not np.all(mesh.live)
            or int(np.sum(mesh.zones==84))!=5899 or int(np.sum(mesh.zones==138))!=22132):
        raise ValueError("Only the original unremapped Lee B grid is eligible")
    with h5py.File(data,"r") as h:
        fields=h["results/1/phase-1"]
        walls=np.r_[face_ids(mesh,37),face_ids(mesh,40)]
        w=dense(fields["faces/SV_UDM_I"],len(mesh.c0))[walls]
        u=dense(fields["cells/SV_UDM_I"],len(fl))[fl]
        mt=dense(fields["cells/SV_MASS_TRANSFER"],len(fl)).ravel()[fl]
        it=int(h["results/residuals/phase-1/continuity/iterations"][-1])
        txt=bytes(h["settings/Data Variables"][0]).decode("utf8",errors="ignore")
        dt=float(re.search(r"(?m)^\(physical-time-step\s+([^\s)]+)\)",txt)[1])
    def same(a):
        return np.all(np.abs(a-t)<=min(64*np.finfo(float).eps*max(1.0,abs(t)),1.e-7*dt))
    if (len(w)!=1066 or not len(u) or w.shape[1]!=72 or u.shape[1]!=72 or
        not np.isfinite(t) or step not in range(112,225,16) or it<=0 or dt!=2.5e-7 or
        not same(0.1+(step-100)*dt) or
        not np.isfinite(w[:,20:49]).all() or not np.isfinite(u[:,20:]).all() or
        not (np.all(w[:,31]==27131) and np.all(w[:,48]==step)
        and same(w[:,24]) and same(w[:,30]) and same(u[:,40])
        and np.all(w[:,47]==w[0,47]) and w[0,47]==0.1<t
        and np.all(w[:,43:45]==[2701089962.,341061846.])
        and np.array_equal(np.sort(u[:,20]),np.arange(1,len(u)+1))
        and np.array_equal(mt,u[:,27]) and np.array_equal(mt+u[:,29],u[:,30]))):
        raise ValueError("CFF macro replay refused: profile, wall signature, fingerprint, clock, index or source mismatch")
    # Check the independent film source against its actual wall power per cell.
    from seed_mesh import polygons, revolved_volume
    ml=u[:,29]
    if (not np.all((ml>=0)&(ml<=u[:,28])) or not np.array_equal(ml,u[:,55])
        or not np.array_equal(ml*2256400.,u[:,35]) or np.any(w[:,35]<0)
        or not np.all(fl[mesh.c0[walls]])):
        raise ValueError("CFF film source mismatch: UDM29, UDM55, UDM35, raw source or wall")
    nodes=mesh.xy[mesh.edges[walls]]
    area=2*np.pi*np.linalg.norm(nodes[:,0]-nodes[:,1],axis=1)*nodes[:,:,1].mean(axis=1)
    pw=np.bincount(mesh.c0[walls],weights=area*w[:,35],minlength=len(fl))[fl]
    mask=np.zeros(len(fl),dtype=bool)
    mask[fl]=(pw!=0)|(ml!=0)
    volumes=np.zeros(len(fl))
    for j,shape in polygons(mesh,mask):
        volumes[j]=revolved_volume(shape)
    if not np.array_equal(pw>0,ml>0) or not np.allclose(ml*2256400.*volumes[fl],pw,rtol=1e-8,atol=0):
        raise ValueError("UDM29 disagrees with summed face heat on fluid cell")
    jj=np.flatnonzero(ml)
    ii=np.flatnonzero(mt)
    if not len(ii):
        raise ValueError("CFF macro replay test requires nonzero source cells")
    with target.open("x",encoding="ascii") as out:
        out.write(f"LEE_DUAL_V1 27131 2701089962 341061846 {step} {it} {t:.17g} {len(u)} {len(ii)} {len(jj)}\n")
        for k in ii:
            out.write(f"{int(u[k,20])} {mt[k]:.17g}\n")
        for k in jj:
            out.write(f"{int(u[k,20])} {ml[k]:.17g}\n")
    return {"nonzero":len(ii),"film_nonzero":len(jj),"film_power_W":float(pw.sum()),"cells":len(u),"step":step,"time":t,"iteration":it,
            "signature":27131,"matched_native_macro":True,"ticket_sha256":sha(target)}

def open_prepared(args, *, ui_mode="gui", on_launch=None, controlled=False, timestep_policy=None):
    verify_inputs()
    if not args.resume:
        args.seed_base_mesh=True
    if args.adapt:
        raise ValueError("This variant uses Fluent's exterior interface adaptation during the run")
    conf,cfg=configuration(args)
    if args.seed_base_mesh and args.refine_seed_contact:
        raise ValueError("--seed-base-mesh and --refine-seed-contact are mutually exclusive")
    if args.resume and (args.refine_seed_contact or args.inherit_seed_temperature or args.seed_base_mesh):
        raise ValueError("Seed options apply only to a fresh run from preheat")
    if args.adapt and not args.resume:
        raise ValueError("--adapt requires a same-run accepted --resume pair")
    case=safe_relative(args.resume or conf["case_file"])
    if not case.name.endswith(".cas.h5"):
        raise ValueError("case_file must end in .cas.h5")
    data=case.with_name(case.name.removesuffix(".cas.h5")+".dat.h5")
    source_time,source_step=clock(data)
    # Experimental fixed-grid continuation only. Raw SHA pairs are verified
    # before metadata localization. CFF array equality is preserved by rewrite_cff.
    if (not args.resume or args.adapt or args.frozen_probe_audit or args.frozen_closure_audit
            or args.profile!="adaptive-lee" or args.closure!="adaptive_lee"
            or load_json(ROOT/"lee_b_original_pairs.json").get(str(source_step))!=[sha(case),sha(data)]):
        raise ValueError("LeeReplayBoth accepts verified original B checkpoint pairs 112:16:224 only")
    timestep = timestep_policy(case,data,source_time,source_step,cfg["dt"],cfg["steps"]) if timestep_policy else None
    if timestep:
        cfg["dt"]=timestep["initial_dt_s"]
    stamp=datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_%fZ")
    run=ROOT/"runs"/("lee_surface_gui_"+stamp)
    run.mkdir(parents=True)
    for name in ("logs","results","reports","fields","diagnostics","checkpoints","legacy_redirect","temp"):
        (run/name).mkdir()
    print("Run folder:",run,flush=True)
    record={"status":"PREPARING","packaged_build":BUILD,
            "profile":args.profile,"expected_face_signature":history_signature(args.profile),"input_case":str(case),
            "input_data":str(data),"input_sha256":{"case":sha(case),"data":sha(data)},
            "configuration":conf,"effective":cfg,"start_time_s":source_time,"start_step":source_step,
            "suggested_final_time_s":source_time+cfg["steps"]*cfg["dt"],
            "calculation_started_by_launcher":False}
    if timestep:
        record["physical_timestep_schedule"]=timestep
        record["suggested_final_time_s"]=timestep["initial_queue_end_s"]
    status_file=run/"diagnostics/gui_ready.json"
    solver=None
    began=time.perf_counter()
    write_json(status_file,record)
    try:
        library,manifest=selected_library(args)
        record["udf_binary_sha256"]=manifest["dll_sha256"]
        record["udf_source_sha256"]=manifest["source_sha256"]
        record["udf_definitions"]=manifest["definitions"]
        shutil.copytree(library,run/LIB,ignore=shutil.ignore_patterns("*.obj","resolve.exe",".sconsign.dblite"))
        local_case,local_data=prepare_at_run(case,data,run/"input",run/LIB/"src")
        if clock(local_data)!=(source_time,source_step):
            raise RuntimeError("Case/data localization changed the accepted physical clock")
        ticket=run/"b24_read_ticket.txt"
        record["cff_import"]=checked_import(local_case,local_data,ticket,args.profile,args.closure)
        write_json(status_file,record)
        config_local=run/"runtime_model.set"
        template=(ROOT/"inputs/runtime_model.template.set").read_text(encoding="utf-8")
        config_local.write_text(template.replace(RUN_TOKEN,run.as_posix()),encoding="utf-8")
        if args.prepare_only:
            record["status"]="PREPARED_WITHOUT_FLUENT"
            write_json(status_file,record)
            return None,run,record
        fluent=find_fluent(args.fluent or conf["fluent_exe"])
        record["fluent_exe"]=str(fluent)
        os.environ.update(TEMP=str(run/"temp"),TMP=str(run/"temp"),NLTK_DATA=str(run/"temp"))
        import ansys.fluent.core as pyfluent
        pyfluent.utils.search=lambda *args,**kwargs:[]
        # The Fluent desktop remains open after this launcher exits.
        solver=pyfluent.launch_fluent(fluent_path=str(fluent),product_version="25.1",
            dimension=2,precision="double",processor_count=cfg["ranks"],mode="solver",
            ui_mode=ui_mode,cwd=str(run),start_timeout=180,start_transcript=False,
            start_watchdog=False,cleanup_on_exit=(ui_mode!="gui"))
        if on_launch:
            record["P_core_bindings"]=on_launch(solver,run)
        record["cortex_pid"]=solver.connection_properties.cortex_pid
        record["fluent_host_pid"]=solver.connection_properties.fluent_host_pid
        # Native Fluent transcript remains active alongside the independent GUI.
        solver.settings.file.start_transcript(file_name=(run/"logs"/"fluent.trn").as_posix())
        settings,udf=solver.settings,solver.tui.define.user_defined
        ev=solver.scheme_eval.scheme_eval
        udf.auto_compile_compiled_udfs("no")
        retain=settings.file.convert_hanging_nodes_during_read
        retain.set_state(False)
        if retain.get_state() is not False:
            raise RuntimeError("Cannot preserve the stored 2D hanging-node hierarchy")
        settings.file.read_case(file_name=local_case.as_posix())
        solver.tui.mesh.check()
        if args.frozen_probe_audit or args.frozen_closure_audit:
            if not args.resume:
                raise ValueError("Provide the saved case via --resume for frozen probe audit")
            allocate_udm(ev,udf,resume=True)
            settings.file.read_data(file_name=local_data.as_posix())
            if read_clock(solver)!=(source_time,source_step):
                raise RuntimeError("Frozen audit did not load the requested physical clock")
            demand(solver,PREFIX+("_closure_audit" if args.frozen_closure_audit else "_probe_audit"))
            if read_clock(solver)!=(source_time,source_step):
                raise RuntimeError("Frozen audit changed the physical clock")
            solver.exit(timeout=20,timeout_force=True,wait=12)
            solver=None
            transcript=(run/"logs"/"fluent.trn").read_bytes().splitlines()
            marker=b"[PM-CLOSURE" if args.frozen_closure_audit else b"[PM-PROBES]"
            rows=[line.decode("ascii",errors="replace") for line in transcript if marker in line]
            if not rows:
                raise RuntimeError("Missing native frozen probe readback")
            record["status"]="FROZEN_PROBES_READ_BACK"
            record["native_probe_report"]=rows
            write_json(status_file,record)
            print(rows[-1],flush=True)
            return None,run,record
        if args.resume:
            allocate_udm(ev,udf,resume=True)
            settings.file.read_settings(file_name=config_local.as_posix())
            record["vapor_eos"]=vapor_eos(settings,ev)
            # Reconfirm the same two vapor-only hooks prior to the import window.
            fluids=settings.setup.cell_zone_conditions.fluid
            if set(fluids.get_object_names())!={"aokeng","liuti"}:
                raise ValueError("Wrong fluid zone set before CFF replay")
            for zone in fluids.get_object_names():
                target=fluids[zone].phase["phase-2"].sources
                expected={"enable":True,"terms":{"mass":[{"option":"udf","udf":f"{PREFIX}_film_vapor::{LIB}"}]}}
                if target.get_state()!=expected:
                    target.set_state(expected)
                if target.get_state()!=expected:
                    raise RuntimeError(f"Missing film source binding before read_data at {zone}")
            if sha(ticket)!=record["cff_import"]["ticket_sha256"]:
                raise RuntimeError("Replay table changed before arming")
            demand(solver,PREFIX+"_b24_arm")
            try:
                settings.file.read_data(file_name=local_data.as_posix())
            finally:
                demand(solver,PREFIX+"_b24_disarm")
            if read_clock(solver)!=(source_time,source_step):
                raise RuntimeError("Unexpected clock after CFF replay")

            lines=(run/"logs"/"fluent.trn").read_bytes().splitlines()
            marks=[x.decode("ascii",errors="replace") for x in lines if b"[B24-CFF " in x]
            record["read_replay_log"]=marks
            write_json(status_file,record)
            if not (any("[B24-CFF FILM]" in x and "status=MATCHED" in x for x in marks)
                    and any("[B24-CFF DISARM]" in x and "ok=1" in x for x in marks)
                    and not any("[B24-CFF MISS]" in x for x in marks)):
                raise RuntimeError("Incomplete macro/film disarm evidence. Do not advance.")
            if args.adapt:
                from seed_mesh import refine_interface

                record["continuation_mesh"]=refine_interface(
                    solver,run/"mesh_continuation",levels=cfg["refinement_levels"],
                    buffer_layers=2,protect_walls=True)
        else:
            from follow_interface import select_interface
            from seed_mesh import apply_seed, refine_interface

            settings.file.read_data(file_name=local_data.as_posix())
            allocate_udm(ev,udf,resume=False)
            if not math.isclose(source_time,0.1,rel_tol=0,abs_tol=2e-12) or source_step!=100:
                raise RuntimeError("Fresh seeding requires the packaged 0.1 s unseeded preheat")
            if args.seed_base_mesh:
                record["initial_mesh"]={"strategy":"retain-preheat-grid"}
            else:
                record["coarse_seed"]=apply_seed(solver,run/"seed_coarse",patch_pressure=False)
                record["initial_mesh"]=refine_interface(
                    solver,run/"mesh_initial",levels=cfg["refinement_levels"],
                    buffer_layers=2,protect_walls=not args.refine_seed_contact,
                    interface_selector=select_interface)
            gas_temperature = None if args.profile=="mechanics" or args.inherit_seed_temperature else 373.1242958054
            record["refined_seed"]=apply_seed(solver,run/"seed_refined",seed_vapor_temperature=gas_temperature)
            settings.file.read_settings(file_name=config_local.as_posix())
            record["vapor_eos"]=vapor_eos(settings,ev)
            settings.file.read_data(file_name=seed_eos_data(Path(record["refined_seed"]["data"]),run).as_posix())
        if settings.setup.materials.fluid["water-vapor"].density.option.get_state()!="ideal-gas":raise RuntimeError("Lost vapor EOS")
        record["autosave"]=enable_autosave(settings,run,cfg["autosave_every"],ev)

        methods=settings.solution.methods
        order=methods.multiphase_numerics.advanced_stability_controls.equation_order
        every_iteration=getattr(args,"vof_every_iteration",False)
        expected_vof_at_end=not (getattr(args,"vof_before_flow",False) or every_iteration)
        order.solve_exp_vof_at_end.set_state(expected_vof_at_end)
        record["explicit_vof_at_step_end"]=order.solve_exp_vof_at_end.get_state()
        multiphase=settings.setup.models.multiphase
        record["implicit_body_force"]=multiphase.advanced_formulation.implicit_body_force.get_state()
        expert=multiphase.advanced_formulation.explicit_expert_options
        if expert.solve_vof_every_iter.is_active():
            expert.solve_vof_every_iter.set_state(every_iteration)
            record["explicit_vof_every_iteration"]=expert.solve_vof_every_iter.get_state()
        else:
            record["explicit_vof_every_iteration"]=False
        if record["explicit_vof_every_iteration"]!=every_iteration:
            raise RuntimeError("Fluent did not apply explicit VOF sub-iteration selection")
        vof=multiphase.vof_parameters.get_state()
        if record["explicit_vof_at_step_end"]!=expected_vof_at_end or vof["vof_formulation"]!="explicit":
            raise RuntimeError("Fluent did not apply the requested explicit-VOF order")
        record["vof_parameters"]=vof
        coupling=getattr(args,"flow_coupling","piso")
        if coupling!="piso":
            set_choice(methods.p_v_coupling.flow_scheme,{coupling})
        record["pressure_velocity"]=methods.p_v_coupling.get_state()
        if str(record["pressure_velocity"].get("flow_scheme","")).lower()!=coupling:
            raise RuntimeError(f"Fluent did not apply {coupling} pressure-velocity coupling")
        relax=settings.solution.controls.under_relaxation
        if coupling == "piso":
            for key,val in (("pressure",.25),("mom",.50),("temperature",.35)):
                relax[key].set_state(val)
        else:
            record["coupled_controls"] = settings.solution.controls.advanced.get_state()
        record["under_relaxation"]=relax.get_state()
        if not settings.solution.controls.advanced.expert.linearized_mass_transfer_udf.get_state():
            raise RuntimeError("Expected the linearized phase-change UDF setting")
        allocate_udm(ev,udf,resume=True)
        record["global_udm"]=UDM_COUNT
        if int(ev("(rpgetvar 'time-step)"))!=source_step or not math.isclose(
            float(ev("(rpgetvar 'flow-time)")),source_time,rel_tol=0,abs_tol=2e-14):
            raise RuntimeError("Loaded physical clock does not match the accepted CFF")

        if bool(ev("(rpgetvar 'adapt/dynamic?)")):
            raise RuntimeError("Disable native in-step auto AMR before using the accepted-step controller")
        calc=settings.solution.run_calculation
        transient=calc.transient_controls
        set_choice(transient.type, {"fixed"})
        transient.time_step_size.set_state(cfg["dt"])
        transient.time_step_count.set_state(cfg["steps"])
        transient.max_iter_per_time_step.set_state(cfg["max_iter"])
        if not math.isclose(float(ev("(rpgetvar 'physical-time-step)")),cfg["dt"],rel_tol=0,abs_tol=1e-14):
            raise RuntimeError("Fluent did not apply the configured dt")
        if (transient.time_step_count.get_state()!=cfg["steps"]
                or transient.max_iter_per_time_step.get_state()!=cfg["max_iter"]):
            raise RuntimeError("Fluent did not apply calculation-panel counts")
        record["calculation_panel"]={"type":transient.type.get_state(),"steps":cfg["steps"],
                                     "dt_s":cfg["dt"],"max_iterations":cfg["max_iter"]}
        calc.reporting_interval.set_state(1)
        residual=settings.solution.monitor.residual
        residual.options.print.set_state(True)
        residual.options.plot.set_state(True)
        record["residuals"]={"print":residual.options.print.get_state(),
                             "plot":residual.options.plot.get_state(),
                             "criteria":residual.equations.get_state()}

        adjust=f'"{PREFIX}_update::{LIB}"'
        ends=" ".join(f'"{name}::{LIB}"' for name in END_HOOKS)
        ev(f"(rpsetvar 'udf/adjust-fcns (list {adjust}))")
        ev(f"(rpsetvar 'udf/execute-at-end-fcns (list {ends}))")
        fluids=settings.setup.cell_zone_conditions.fluid
        if set(fluids.get_object_names())!={"aokeng","liuti"}:
            raise RuntimeError("Fluid zone names differ from the packaged geometry")
        record["bound_phase_sources"]=[]
        for zone in fluids.get_object_names():
            fluids[zone].phase["phase-1"].sources.enable.set_state(False)
            name=f"{PREFIX}_film_vapor::{LIB}"
            target=fluids[zone].phase["phase-2"].sources
            expected={"enable":True,"terms":{"mass":[{"option":"udf","udf":name}]}}
            target.set_state(expected)
            if target.get_state()!=expected:
                raise RuntimeError(f"Film vapor source is not bound at {zone}")
            record["bound_phase_sources"].append({"zone":zone,"phase":"phase-2","udf":name})

        if args.closure != "probes":
            demand(solver,PREFIX+"_closure_"+args.closure)
        record["macroscopic_closure"]=args.closure
        demand(solver,PREFIX+("_resume" if args.resume else "_start"))
        if conf["enable_axis_cleanup"]:
            demand(solver,"axis_drop_enable_auto")
        demand(solver,"axis_drop_auto_status")
        demand(solver,"departure_watch_snapshot")
        record["history_mode"]="resume" if args.resume else "new_after_seed"
        if not args.resume:
            demand(solver,"axis_harness_sync")
            initial=run/"results"/"seeded.cas.h5"
            settings.file.write_case_data(file_name=initial.as_posix())
            if not math.isclose(clock(initial.with_name("seeded.dat.h5"))[0],source_time,abs_tol=2e-14):
                raise RuntimeError("Seeded CFF did not preserve the input physical clock")
            record["seeded_case"]=str(initial)
        end_step=int(ev("(rpgetvar 'time-step)"))
        end_time=float(ev("(rpgetvar 'flow-time)"))
        if end_step!=source_step or not math.isclose(end_time,source_time,rel_tol=0,abs_tol=2e-14):
            raise RuntimeError("Physical time advanced during GUI preparation")
        if calc.iterating():
            raise RuntimeError("Fluent is already iterating at the GUI handoff")
        record["gui_handoff"]={"flow_time_s":end_time,"step":end_step}
        record["setup_wall_seconds"]=time.perf_counter()-began
        record["status"]="READY_FOR_MANUAL_RUN"
        write_json(status_file,record)
        if not controlled:
            print(f"Fluent ready at t={end_time:.9f} s (step {end_step}). Click Calculate yourself.",flush=True)
        return solver,run,record
    except Exception:
        record["status"]="FAILED"
        record["traceback"]=traceback.format_exc()
        write_json(status_file,record)
        if solver is not None:
            try:
                solver.exit(timeout=20,timeout_force=True)
            except Exception as error:
                print(error,file=sys.stderr)
        raise


def main():
    try:
        _,run,record=open_prepared(arguments())
        print(record["status"],run/"diagnostics/gui_ready.json",flush=True)
        return 0
    except Exception:
        traceback.print_exc()
        return 1


if __name__=="__main__":
    sys.exit(main())
