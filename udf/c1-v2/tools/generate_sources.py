"""Generate ACTUAL standalone Fluent C from the frozen, already used engine.

This delivery makes the existing interface gate explicit and adds clearly
scoped gross-evaporation diagnostics. It does NOT implement the unqualified
independent-reservoir wall-film prototype, or pretend to fix its native gate.
Old sources are read only. All generated C files include their configuration.
"""
from pathlib import Path
import argparse
import json
import shutil

ROOT = Path(__file__).resolve().parents[1]
MODELS = ("lee", "ihf", "tanasawa", "schrage")
GEOMETRIES = (("axisymmetric", "axi"), ("planar", "2d"), ("three_dimensional", "3d"))
BUILD = "FLUENT_INTERFACE_ML_20261027_C1"

INTERFACE_HELPER = r'''
/* Interface LOCATION, common to all FOUR macro models. This is a VOF
 * interface-cell band, not an exact zero-thickness PLIC surface.
 * Lee already has volumetric units: do NOT multiply it by |grad(alpha)|.
 * Tanasawa/Schrage start as surface fluxes, so THEIR volumetric conversion
 * legitimately uses the area density |grad(alpha)| in pm_macro_raw(). */
static int pm_macro_interface_active(double av,double grad)
{
 return pm_finite(av)&&pm_finite(grad)&&
  av>PM_ALPHA_MIN&&av<PM_ALPHA_MAX&&grad>PM_INTERFACE_GRAD_MIN;
}
'''

DIAG_GLOBALS = r'''
/* Extra REPORTING ONLY. Per-start/resume accepted-step segment, NOT saved
 * into data and NOT claimed to be the whole bubble-cycle history. All node
 * replicas hold the same global rates; NEVER PRF-sum these replicas again. */
static double pm_seg_start=0.0,pm_seg_evap=0.0,pm_seg_cond=0.0,pm_seg_film=0.0;
static int pm_seg_steps=0,pm_seg_last_step=-1,pm_seg_valid=0;
static void pm_gross_segment_reset(void);
static void pm_gross_segment_accept(void);
static void pm_gross_report(void);
'''

DIAG_FUNCTIONS = r'''
static void pm_gross_rates(double *evap,double *cond,double *film)
{
 int i;*evap=*cond=*film=0.0;
 for(i=0;i<pm_nc;i++){
  *evap+=pm_max(pm_cells[i].macro,0.0)*pm_cells[i].V;
  *cond+=pm_max(-pm_cells[i].macro,0.0)*pm_cells[i].V;
  *film+=pm_cells[i].ml*pm_cells[i].V;
 }
}
static void pm_gross_segment_reset(void)
{
 pm_seg_start=(double)CURRENT_TIME;pm_seg_evap=pm_seg_cond=pm_seg_film=0.0;
 pm_seg_steps=0;pm_seg_last_step=N_TIME;pm_seg_valid=1;
}
static void pm_gross_segment_accept(void)
{
 double evap,cond,film,e,c,f;
 if(!pm_seg_valid||N_TIME<=pm_seg_last_step)return;
 pm_gross_rates(&evap,&cond,&film);
 e=pm_seg_evap+evap*pm_cache_dt;
 c=pm_seg_cond+cond*pm_cache_dt;
 f=pm_seg_film+film*pm_cache_dt;
 if(!pm_finite(e)||!pm_finite(c)||!pm_finite(f)||pm_seg_steps==INT_MAX){
  pm_seg_valid=0;
  if(pm_rank()==0)Message("[PM GROSS] reporting segment invalid (nonfinite/overflow); physical source laws unchanged.\n");
  return;
 }
 pm_seg_evap=e;pm_seg_cond=c;pm_seg_film=f;
 pm_seg_last_step=N_TIME;pm_seg_steps++;
}
static void pm_gross_report(void)
{
 double e,c,f,total,segment;
 if(pm_rank()!=0)return;
 pm_gross_rates(&e,&c,&f);total=e+f;
 Message("[PM GROSS] cache_step=%d cache_end_t=%.12g source_state=%s macro_evap=%.9g " PM_MASS_UNIT " macro_cond=%.9g " PM_MASS_UNIT " film_evap=%.9g " PM_MASS_UNIT,
  pm_cache_step,pm_cache_time,
  pm_clock_equal(pm_cache_time,pm_last_commit,pm_cache_dt)?"ACCEPTED":"TRIAL_OR_NEXT_INTERVAL",
  e*PM_INTEGRAL_FACTOR,c*PM_INTEGRAL_FACTOR,f*PM_INTEGRAL_FACTOR);
 if(total>0.0)Message(" film_fraction_gross=%.9g\n",f/total);
 else Message(" film_fraction_gross=undefined(no-positive-evaporation)\n");
 if(!pm_seg_valid){Message("[PM SEGMENT] no valid accepted-step segment.\n");return;}
 segment=pm_seg_evap+pm_seg_film;
 Message("[PM SEGMENT] start_t=%.12g end_t=%.12g accepted_steps=%d macro_evap=%.9g " PM_INVENTORY_UNIT " macro_cond=%.9g " PM_INVENTORY_UNIT " film_evap=%.9g " PM_INVENTORY_UNIT,
  pm_seg_start,(double)CURRENT_TIME,pm_seg_steps,
  pm_seg_evap*PM_INTEGRAL_FACTOR,pm_seg_cond*PM_INTEGRAL_FACTOR,pm_seg_film*PM_INTEGRAL_FACTOR);
 if(segment>0.0)Message(" film_fraction_gross=%.9g",pm_seg_film/segment);
 else Message(" film_fraction_gross=undefined(no-positive-evaporation)");
 Message("; RESET_ON_START_RESUME=1 NOT_SAVED_IN_DATA=1 NOT_AUTOMATICALLY_FULL_CYCLE=1\n");
}
'''


def once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"expected one stable anchor, got {text.count(old)}: {old[:90]}")
    return text.replace(old, new, 1)


def build_engine(frozen):
    engine = (frozen/"common"/"pm_engine.h").read_text(encoding="utf-8")
    engine = once(engine, "static double pm_tanasawa_coefficient(",
                  INTERFACE_HELPER+"\nstatic double pm_tanasawa_coefficient(")
    engine = once(engine,
                  "if(p->av>PM_ALPHA_MIN&&p->av<PM_ALPHA_MAX&&p->ga>PM_INTERFACE_GRAD_MIN) {",
                  "if(pm_macro_interface_active(p->av,p->ga)) {")
    engine = once(engine, "static void pm_report(void);",
                  "static void pm_report(void);\n"+DIAG_GLOBALS)
    engine = once(engine, " pm_ready=pm_cache_valid=0;pm_cache_step=pm_cache_iter=-1;\n pm_cache_time=-1.0;",
                  " pm_ready=pm_cache_valid=0;pm_cache_step=pm_cache_iter=-1;\n pm_seg_valid=0;\n pm_cache_time=-1.0;")
    engine = once(engine, "static void pm_report(void)\n{", DIAG_FUNCTIONS+"\nstatic void pm_report(void)\n{")
    engine = once(engine,
                  ' if(D>0.0&&L/D>0.10) Message("[PM] WARNING:',
                  ' pm_gross_report();\n if(D>0.0&&L/D>0.10) Message("[PM] WARNING:')
    engine = once(engine,
                  " pm_heat_net_W=pm_heat_throughput_W=pm_heat_max_dT=0.0;\n if(pm_rank()==0)Message(\"[PM FINAL] %s;",
                  " pm_heat_net_W=pm_heat_throughput_W=pm_heat_max_dT=0.0;\n pm_gross_segment_reset();\n if(pm_rank()==0)Message(\"[PM FINAL] %s;")
    engine = once(engine,
                  " pm_committed_step=N_TIME;pm_bridge_locked=0;",
                  " pm_gross_segment_accept();\n pm_committed_step=N_TIME;pm_bridge_locked=0;")
    # Report AFTER the accepted diagnostic update; no pre-accepted history.
    engine = once(engine,
                  " if(PM_REPORT_EVERY>0 && N_TIME%PM_REPORT_EVERY==0) pm_report();\n}",
                  " /* Automatic reporting is in the successful outer commit. */\n}")
    engine = once(engine,
                  " stamp=pm_fast_clock();pm_publish(1);pm_perf.publish+=pm_fast_clock()-stamp;\n}\n#endif",
                  " stamp=pm_fast_clock();pm_publish(1);pm_perf.publish+=pm_fast_clock()-stamp;\n if(PM_REPORT_EVERY>0 && N_TIME%PM_REPORT_EVERY==0) pm_report();\n}\n#endif")
    return engine


def generate(frozen):
    if ROOT.resolve() == frozen.resolve():
        raise ValueError("never generate into the frozen package")
    engine = build_engine(frozen)
    (ROOT/"common").mkdir(exist_ok=True)
    (ROOT/"common"/"pm_engine.h").write_text(engine, encoding="utf-8")
    math_header = (frozen/"common"/"pm_geometry_math.h").read_text(encoding="utf-8")
    (ROOT/"common"/"pm_geometry_math.h").write_text(math_header, encoding="utf-8")
    standalone = engine.replace('#include "pm_geometry_math.h"', math_header.rstrip()+"\n")
    (ROOT/"config").mkdir(exist_ok=True)
    for geometry, prefix in GEOMETRIES:
        (ROOT/geometry).mkdir(exist_ok=True)
        for model in MODELS:
            config = (frozen/"config"/f"{geometry}_{model}.h").read_text(encoding="utf-8")
            config = config.replace("BOILING_ML_FINAL_20261021", BUILD)
            config = ("/* ACTUAL Fluent standalone UDF. Existing interface-local macro +\n"
                      " * swept-film/depletion baseline; NOT a new wall-transport solver.\n"
                      " * Changes: explicit SAME interface gate, gross/segment diagnostics. */\n"+config)
            (ROOT/"config"/f"{geometry}_{model}.h").write_text(config, encoding="utf-8")
            source = (config.rstrip()+"\n"+standalone).replace("pmf_model_geom_", f"pmf_{model}_{prefix}_")
            (ROOT/geometry/f"{model}_ml.c").write_text(source, encoding="utf-8")
    # Deliberately unchanged legacy signature3001: old-history use ONLY.
    (ROOT/"compatibility").mkdir(exist_ok=True)
    shutil.copyfile(frozen/"compatibility"/"lee_axisymmetric_restart.c",
                    ROOT/"compatibility"/"lee_axisymmetric_restart.c")
    # Reuse mature source contracts/mock headers; only adapt gate spelling.
    (ROOT/"tests").mkdir(exist_ok=True)
    for name in ("test_final.py", "test_geometry_math.py", "test_restart_state.py", "physics_baseline_sha256.json"):
        data = (frozen/"tests"/name).read_text(encoding="utf-8")
        if name == "test_final.py":
            data = data.replace(
                'self.assertIn("if(p->av>PM_ALPHA_MIN&&p->av<PM_ALPHA_MAX&&p->ga>PM_INTERFACE_GRAD_MIN)", update)',
                'self.assertIn("if(pm_macro_interface_active(p->av,p->ga))", update)')
        (ROOT/"tests"/name).write_text(data, encoding="utf-8")
    (ROOT/"tests"/"shim").mkdir(exist_ok=True)
    for file in (frozen/"tests"/"shim").iterdir():
        if file.is_file():
            shutil.copyfile(file, ROOT/"tests"/"shim"/file.name)
    print(json.dumps({"status": "GENERATED_ACTUAL_FLUENT_C", "mainline_c": 12,
                      "legacy_compatibility_c": 1, "fluent_executed": False,
                      "full_wall_transport_implemented": False}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, default=ROOT.parent/"BOILING_ML_FINAL_2026-10-21")
    generate(parser.parse_args().frozen)
