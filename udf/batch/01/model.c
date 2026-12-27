/* Native batch frozen-source copy. Original SHA256: dc92122247ddda599feed13bc4a7123f64f20e8136c76e214987e6b94e56e1ec.
 * Only audited configuration substitutions below; see sources.json. */
/* RESTART FIX RFIX-20261020-B, based on original SHA256
 * 48810BDE560D1BD2140DCA6C30182BF922178A100E58A88958EFE39D08EA7959.
 * SINGLE-PIT AXISYMMETRIC ONLY, Fluent 2025 R1, double precision, 64 UDM.
 * Read README.md. This is a restart lifecycle repair, NOT a tip-shape fix.
 * Constitutive constants/history signature are unchanged. If a source is
 * requested before the first resumed Adjust, ONLY that interval uses a
 * frozen accepted-state phase/film predictor. Ordinary heat is refreshed;
 * first-interval new deposition is accepted at its end without retroactive
 * evaporation. Later intervals retain the original per-Adjust algorithm.
 * All public names use lee_rfix_ to prevent mixed-library cache identity.
 * No source callback performs MPI or modifies persistent film history.
 * No Fluent runtime validation has been performed in this environment.
 */
/* LEE-ML FAST-R3, CONSTANT SATURATION TEMPERATURE VARIANT (2026-10-19).
 * Based on the user's uploaded lee_ml.c; the original file is NOT modified.
 * FIXED Tsat = 373.12429580541163 K (IAPWS at 101325 Pa).
 * Original fixed-Tsat baseline kept below; see RFIX header for the restart
 * integration repair and renamed hooks. UDM layout/signature stay compatible.
 * Wall/shadow IDs are set from the latest conversation example: VERIFY them
 * on the actual Fluent mesh before running. This is a 2D-axisymmetric,
 * fixed-conformal-mesh, double-precision-only UDF.
 * COMPILE ONLY THIS .c FILE; do not compile together with the original.
 * NOT compiled or runtime-tested with Ansys Fluent here. */
#define PM_MODEL_KIND 1
/* Keep original FAST-R3 physics, per-Adjust evaluation and heat ledger.
 * Fixed topology/partition mandatory; start a NEW film history when changing
 * from pressure-dependent to constant Tsat mode. */
#ifndef PM_FAST_FIELDS
#define PM_FAST_FIELDS 1
#endif
#ifndef PM_FAST_TREE_BCAST
#define PM_FAST_TREE_BCAST 1
#endif
#ifndef PM_FAST_AUDIT_EVERY_STEPS
#define PM_FAST_AUDIT_EVERY_STEPS 100
#endif

/* Parallel fixed-mesh reference; compile ONE wrapper. See README.md. */
#ifndef PM_FLUENT_H
#define PM_FLUENT_H
#include "udf.h"
#include "sg.h"
#include "sg_mphase.h"
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdio.h>
#define PM_RFIX_BUILD "RFIX-20261020-B"
/* Research reference; read README.md BEFORE compiling or hooking. */
#ifndef PM_CONFIG_H
#define PM_CONFIG_H
#define PM_LIQUID_INDEX 0
#define PM_VAPOR_INDEX 1
#define PM_UDM_COUNT 64
/* 0..19 are deliberately untouched; 20..63 belong exclusively to this UDF. */
#define PM_WALL_COUNT 2
/* From the latest user-confirmed single-pit mesh conversation.
 * VERIFY: fluid wall 37 -> solid shadow 5; fluid wall 40 -> shadow 4. */
static const int pm_wall_ids[PM_WALL_COUNT] = {37,40};
static const int pm_shadow_ids[PM_WALL_COUNT] = {5,4};
#define PM_PIT_MOUTH_X 0.010
#define PM_PIT_RADIUS 0.00045
#define PM_PIT_BOTTOM_X 0.009
/* Fixed Tsat mode: IAPWS water boiling temperature at 101325 Pa.
 * Pressure is still read/checked but does not alter saturation temperature. */
#define PM_TSAT_FIXED_K 373.12429580541163
/* Separate persistent wall-history signature prevents accidental resume of
 * pressure-dependent-film data with a different constitutive Tsat law. */
#define PM_HISTORY_SIGNATURE (3000 + PM_MODEL_KIND)
#define PM_GEOM_TOL 1.0e-10
#define PM_MAX_CELLS 200000
#define PM_MAX_WALL_FACES 20000
#define PM_MAX_NEIGHBORS 64
#define PM_AXISYM_FACTOR 6.2831853071795864769
#define PM_HFG 2.2564e6
#define PM_RV 461.5228083
#define PM_SIGMA 0.05891
#define PM_LEE_FE 100.0
#define PM_LEE_FC 100.0
#define PM_ACCOMMODATION 0.0345
#define PM_IHF_CL 1.0
#define PM_IHF_CV 1.0
#define PM_ALPHA_MIN 0.01
#define PM_ALPHA_MAX 0.99
#define PM_TEMP_DEADBAND 0.05
#define PM_IHF_TEMP_GATE 0
#define PM_MAX_MASS_CO 0.05
#define PM_MAX_DONOR_FRACTION 0.10
#define PM_WET_ALPHA_V_MAX 0.10
#define PM_SWEEP_ALPHA_V 0.50
#define PM_REWET_STEPS 2
#define PM_MIN_SWEEP_ALPHA_CHANGE 1.0e-4
#define PM_MIN_TANGENT_GRAD 1.0
#define PM_CA_MIN 1.0e-8
#define PM_CA_MAX 0.01
#define PM_DRY_DELTA 1.0e-9
#define PM_MAX_FILM_CELL_FRACTION 0.20
#define PM_WALL_NORMAL_COS_MIN 0.98
/* 0: local meridional curvature (engineering LL extension, works on smooth
 *    pit walls too, ONLY when curvature passes resolution/quality checks).
 * 1: Zhang2024 Rayleigh matching, PLATFORM ONLY, near-hemisphere gate.
 * No fixed-micrometre thickness fallback is used in either mode. */
#define PM_RM_METHOD 0
#define PM_MIN_CURVATURE_RADIUS_IN_H 2.0
#define PM_MAX_LOCAL_RM 0.005
#define PM_HEMISPHERE_ASPECT_MIN 0.7
#define PM_HEMISPHERE_ASPECT_MAX 1.3
/* Reject normal-distance / centroid-distance ratios below this value. */
#define PM_MIN_NORMAL_DISTANCE_RATIO 0.50
/* One-phase wall conductance is a first-order normal two-point approximation.
 * These hooks REPLACE the original coupled-wall heat path, never add to it. */
#define PM_FILM_ENABLED 0
#define PM_REPORT_EVERY 100
/* Accepted-step net heat defect of the semi-implicit REGULAR exchange.
 * Source callbacks use frozen opposite-side T and current local T. Thus
 * equal/opposite exchange is recovered at NONLINEAR convergence, not
 * guaranteed at an unconverged iterate. Never commit film history if the
 * reconstructed end-state defect exceeds abs + rel*throughput tolerance.
 * Absolute tolerance is FULL-REVOLUTION watts. Not a heat-flux limiter. */
#define PM_HEAT_BALANCE_REL_TOL 1.0e-3
#define PM_HEAT_BALANCE_ABS_TOL_W 1.0e-8
#endif


/* Performance counters do not change the constitutive equations. C clock()
 * is implementation-dependent (often CPU time); Fluent Timer remains the
 * wall-clock benchmark. Counters and times reported below are rank0 ONLY. */
typedef struct {
 double fields,physics,pair,publish,commit,fast_calls,full_calls;
 double tsat_calls,tsat_hits,psat_calls;
} PMPerf;
static PMPerf pm_perf={0};
static double pm_fast_clock(void)
{
 clock_t value=clock();
 return value==(clock_t)-1?0.0:(double)value/(double)CLOCKS_PER_SEC;
}

#ifndef PM_CORE_H
#define PM_CORE_H
#include <math.h>
#include <float.h>
#define PM_PI 3.1415926535897932384626433832795
enum PMModel { PM_LEE=1, PM_IHF=2, PM_TANASAWA=3, PM_SCHRAGE=4 };
typedef struct {
 double av,rl,rv,T,Ts,pv,kl,kv,gax,gay,gTx,gTy,hfg,Rv,ac,fe,fc,cl,cv;
} PMInput;
static int pm_finite(double x) { return x==x && fabs(x)<=DBL_MAX; }
static double pm_min(double a,double b) { return a<b?a:b; }
static double pm_max(double a,double b) { return a>b?a:b; }
static double pm_clip(double x,double a,double b) { return pm_max(a,pm_min(b,x)); }
/* IAPWS SR1-86(1992), saturation pressure [Pa]; invalid -> -1. */
static double pm_psat(double T)
{
 double tau,s;
 if(!pm_finite(T)||T<273.16||T>647.096) return -1.0;
 tau=1.0-T/647.096;
 s=-7.85951783*tau+1.84408259*pow(tau,1.5)-11.7866497*pow(tau,3.0)
   +22.6807411*pow(tau,3.5)-15.9618719*pow(tau,4.0)+1.80122502*pow(tau,7.5);
 return 22.064e6*exp(647.096/T*s);
}
/* CONSTANT Tsat: preserve original pressure-range checks at the water
 * saturation-correlation endpoints, but DO NOT invert p -> Tsat.
 * Endpoint evaluations happen only once per MPI process; no nonlinear solve.
 * The FAST verifier checks fixed-Tsat consistency instead of comparing
 * with the previous pressure-dependent inverse solver. */
static double pm_tsat(double p)
{
 static double plo=-1.0,phi=-1.0;
 if(plo<0.0){
  plo=pm_psat(273.16);phi=pm_psat(647.096);
  pm_perf.psat_calls+=2.0;
 }
 if(!pm_finite(p)||p<plo||p>phi)return -1.0;
 pm_perf.tsat_calls+=1.0;
 return PM_TSAT_FIXED_K;
}

/* IAPWS SR1-86(1992), eq.3: saturated VAPOR density, kg/m3.
 * This is a kinetic-reference property, not a Fluent material assignment. */
static double pm_rhov_sat(double T)
{
 double tau,s;
 if(!pm_finite(T)||T<273.16||T>647.096) return -1.0;
 tau=1.0-T/647.096;
 s=-2.03150240*pow(tau,1.0/3.0)-2.68302940*pow(tau,2.0/3.0)
   -5.38626492*pow(tau,4.0/3.0)-17.2991605*pow(tau,3.0)
   -44.7586581*pow(tau,37.0/6.0)-63.9201063*pow(tau,71.0/6.0);
 return 322.0*exp(s);
}
static double pm_deadband(double d,double eps)
{ return d>eps?d-eps:(d< -eps?d+eps:0.0); }
static double pm_band_weight(double av,double lo,double hi)
{
 double z; if(av<=lo||av>=hi) return 0.0;
 z=(av-lo)/(hi-lo);return 16.0*z*z*(1.0-z)*(1.0-z);
}
static double pm_tanasawa_coefficient(double rv,double hfg,double Ts,double Rv,double ac)
{
 if(!pm_finite(rv)||!pm_finite(hfg)||!pm_finite(Ts)||!pm_finite(Rv)||!pm_finite(ac)||
    rv<=0.0||hfg<=0.0||Ts<=0.0||Rv<=0.0||ac<=0.0||ac>1.0) return -1.0;
 return 2.0*ac/(2.0-ac)*rv*hfg/sqrt(2.0*PM_PI*Rv*Ts*Ts*Ts);
}
/* Sm [kg/m3/s]. Kinetic laws use Ti=Tv=T: explicitly a one-temperature VOF
 * approximation. Schrage is NON-temperature-linearized but SMALL-DRIFT,
 * not the original implicit exact Schrage equation. ok=0 -> reject input. */
static double pm_macro_raw(int model,const PMInput *a,int *ok)
{
 double g,j,c,p;
 *ok=0;
 if(!a||!pm_finite(a->T)||!pm_finite(a->Ts)||!pm_finite(a->av)||
    !pm_finite(a->rl)||!pm_finite(a->rv)||!pm_finite(a->hfg)||
    !pm_finite(a->gax)||!pm_finite(a->gay)||a->T<=0.0||a->Ts<=0.0||
    a->av<0.0||a->av>1.0||a->rl<=0.0||a->rv<=0.0||a->hfg<=0.0) return 0.0;
 g=sqrt(a->gax*a->gax+a->gay*a->gay);
 if(model==PM_LEE)
  j=(a->T>=a->Ts?a->fe*(1.0-a->av)*a->rl:a->fc*a->av*a->rv)*(a->T-a->Ts)/a->Ts;
 else if(model==PM_IHF)
  j=-(a->cl*a->kl*(1.0-a->av)+a->cv*a->kv*a->av)*(a->gax*a->gTx+a->gay*a->gTy)/a->hfg;
 else if(model==PM_TANASAWA) {
  c=pm_tanasawa_coefficient(a->rv,a->hfg,a->Ts,a->Rv,a->ac);
  if(c<0.0) return 0.0; j=c*(a->T-a->Ts)*g;
 } else if(model==PM_SCHRAGE) {
  p=pm_psat(a->T);
  if(p<0.0||a->pv<=0.0||a->ac<=0.0||a->ac>1.0||a->Rv<=0.0) return 0.0;
  c=2.0*a->ac/(2.0-a->ac)/sqrt(2.0*PM_PI*a->Rv);
  j=c*(p/sqrt(a->T)-a->pv/sqrt(a->T))*g;
 } else return 0.0;
 *ok=pm_finite(j); return *ok?j:0.0;
}
/* Positive and negative requests are LIMITED SEPARATELY: no cancellation
 * can hide simultaneous donor depletion. A single scale preserves split
 * macro/film fractions and therefore mass/heat consistency. */
static int pm_limit(double macro,double film,double av,double rl,double rv,
 double dt,double maxco,double donor_fraction,double *factor,double *co)
{
 double pos,neg,cap,scale=1.0,mag;
 if(!pm_finite(macro)||!pm_finite(film)||film<0.0||!pm_finite(dt)||dt<=0.0||
    !pm_finite(av)||!pm_finite(rl)||!pm_finite(rv)||!pm_finite(maxco)||
    !pm_finite(donor_fraction)||av<0.0||av>1.0||rl<=0.0||rv<=0.0||maxco<=0.0||
    donor_fraction<=0.0||donor_fraction>1.0) return 0;
 pos=pm_max(macro,0.0)+film;neg=pm_max(-macro,0.0);mag=pos+neg;
 *co=mag*dt/pm_min(rl,rv);
 cap=maxco*pm_min(rl,rv)/dt;
 if(mag>0.0) scale=pm_min(scale,cap/mag);
 if(pos>0.0) scale=pm_min(scale,donor_fraction*(1.0-av)*rl/(dt*pos));
 if(neg>0.0) scale=pm_min(scale,donor_fraction*av*rv/(dt*neg));
 *factor=pm_clip(scale,0.0,1.0);
 return pm_finite(*co)&&pm_finite(*factor);
}
/* Weighted local least squares with inverse-distance weights. */
static int pm_solve_gradient(double xx,double xy,double yy,double bx,double by,
 double *gx,double *gy)
{
 double tr=xx+yy,det=xx*yy-xy*xy;
 if(!pm_finite(det)||tr<=0.0||det<=1.0e-8*tr*tr) return 0;
 *gx=(yy*bx-xy*by)/det;*gy=(xx*by-xy*bx)/det;
 return pm_finite(*gx)&&pm_finite(*gy);
}
/* Zhang2024 eqs 2.13--2.18. Scaling x=Rb*y avoids dimensional cubic
 * conditioning. Only nonaccelerating growth guarantees this root branch. */
static double pm_zhang_rm(double Rb,double U,double acc,double rl,double sigma)
{
 double b3,b2,lo=0.0,hi=1.0,y,k;int n;
 if(!pm_finite(Rb)||!pm_finite(U)||!pm_finite(acc)||!pm_finite(rl)||!pm_finite(sigma)||Rb<=0.0||U<=0.0||
    acc>0.0||rl<=0.0||sigma<=0.0) return -1.0;
 b3=rl/sigma*(U*U*Rb-acc*Rb*Rb/3.0);b2=-rl*acc*Rb*Rb/(2.0*sigma);
 for(n=0;n<80;n++) {y=0.5*(lo+hi);if(b3*y*y*y+b2*y*y+y-1.0<0.0) lo=y;else hi=y;}
 y=0.5*(lo+hi);k=(3.0*b3*y*y+2.0*b2*y+1.0)/Rb;
 return k>0.0?1.0/k:-1.0;
}
static double pm_ll_delta(double Rm,double U,double mu,double sigma)
{
 if(!pm_finite(Rm)||!pm_finite(U)||!pm_finite(mu)||!pm_finite(sigma)||
    Rm<=0.0||U<=0.0||mu<=0.0||sigma<=0.0) return -1.0;
 return 1.34*Rm*pow(mu*U/sigma,2.0/3.0);
}
/* Exact depletion at frozen solid-cell T, frozen properties and resistance
 * Rs=ds/ks+Ri. Stop at dry cutoff WITHOUT discarding its residual mass.
 * q is the TIME-AVERAGED heat, consistent with the finite mass consumed. */
static int pm_film_step(double delta,double dry,double dt,double dT,double kl,
 double Rs,double rl,double hfg,double *next,double *q)
{
 double b,x,loss,available;
 *next=delta;*q=0.0;
 if(!pm_finite(delta)||!pm_finite(dry)||!pm_finite(dt)||!pm_finite(dT)||!pm_finite(Rs)||
    !pm_finite(kl)||!pm_finite(rl)||!pm_finite(hfg)||
    delta<0.0||dry<0.0||dt<=0.0||kl<=0.0||Rs<0.0||rl<=0.0||hfg<=0.0) return 0;
 if(delta<=dry||dT<=0.0) return 1;
 b=kl*Rs;x=delta+b;available=2.0*kl*dT*dt/(rl*hfg);
 /* Rationalized root prevents catastrophic cancellation for tiny dt. */
 if(available>=x*x-(dry+b)*(dry+b)) *next=dry;
 else {loss=available/(x+sqrt(pm_max(0.0,x*x-available)));*next=pm_max(dry,delta-loss);}
 *q=rl*hfg*(delta-*next)/dt;
 return pm_finite(*next)&&pm_finite(*q);
}
#endif

#if !RP_2D || !RP_DOUBLE
#error "PM requires 2-D DOUBLE precision and a fixed conformal axisymmetric mesh."
#endif
#ifndef PM_MODEL_KIND
#error "Compile exactly one model wrapper."
#endif
/* Host participates ONLY in the pressure broadcast, never in mesh access. */
static real pm_operating_pressure=0.0;
static void pm_pressure_sync(void)
{
#if !RP_NODE
 pm_operating_pressure=RP_Get_Real("operating-pressure");
#endif
 host_to_node_real_1(pm_operating_pressure);
}
#if !RP_HOST
/* Owner-only packets, global deterministic graph, NO communication in callbacks.
 * All compute ranks hold the same reference mesh/physics replica. O(global N)
 * memory per rank; intended for the present ~14k-cell case, not a scalable CFD
 * decomposition. Cell keys are (fluid flag, zone id, exact double centroid).
 * No remote cell_t, Thread*, face_t or ghost phase values are communicated.
 */
#ifndef PM_RUNTIME_H
#define PM_RUNTIME_H
enum PMCellUDM {PC_INDEX=20,PC_GAX,PC_GAY,PC_GTX,PC_GTY,PC_GA,
 PC_MAC_RAW,PC_MAC,PC_ML_RAW,PC_ML,PC_TOTAL,PC_LIMIT,PC_CO,PC_AOV,
 PC_DELTA,PC_QML,PC_STATUS,PC_CONNECTED,PC_TW,PC_TRIAL,PC_TIME,
 PC_PABS,PC_TSAT,PC_KAPPA,PC_BIRTHS,PC_RHOV_SAT};
enum PMFaceUDM {PF_DELTA=20,PF_ALPHA,PF_STATE,PF_BIRTH,PF_TIME,
 PF_WET_COUNT,PF_GENERATION,PF_DELTA0,PF_RB,PF_RBU,PF_STATS_TIME,
 PF_SIGNATURE,PF_EVAP,PF_LOSS,PF_RETURN,PF_Q,PF_TW,PF_SPEED,PF_RM,
 PF_CA,PF_REJECT,PF_DEPOSITED,PF_RHOL};
enum PMState {PS_UNSEEN=0,PS_WET=1,PS_FILM=2,PS_DRY=3};
typedef struct {
 int owner,fluid,zone,heat_required,heat_seen,transfer_seen;double x,y,V,h,av,T,rl,rv,kl,kv,mu,p,Ts;
 int off,nn,first,connected;double gx,gy,tx,ty,ga,nx,ny,kappa;
 double macro,ml,mlraw,factor,co,energy,birth_volume,old_volume,area;
 double energy_diag,energy_Tref;
 double udm[PM_UDM_COUNT];
} PMCell;
typedef struct {
 int wall,shadow,ci,si,next;double x,y,A,nx,ny,df,ds,h;
 double base,trial,qraw,q,qbase,qfilm,qregular,Tw,speed,Rm,Ca,predicted,
 active_dt,birth_time,film_duration,conductance,regular_fraction;
 int born,fresh,reject,thermal;
 double hist[PM_UDM_COUNT];
} PMFace;
typedef struct {cell_t c;Thread *t;int gi;} PMLocalCell;
typedef struct {
 face_t f;Thread *t;int gi,solid;cell_t c0;Thread *t0;
 double x,y,A,ax,ay;
} PMLocalFace;
enum {PM_CW=16,PM_EW=6,PM_FW=10+PM_UDM_COUNT-20};
static PMCell *pm_cells=NULL;
static PMFace *pm_faces=NULL;
static PMLocalCell *pm_lc=NULL;
static PMLocalFace *pm_lf=NULL;
static int *pm_neighbors=NULL,*pm_queue=NULL;
static real *pm_saved_edges=NULL;
/* Rank-order permutation + variable-width persistent field buffers.
 * Fluid: T,av,rhol,rhov,kl,kv,mul,pabs,Tsat (9); solid: T,k (2). */
static int *pm_fast_order=NULL,*pm_fast_counts=NULL,*pm_fast_sizes=NULL,*pm_fast_offsets=NULL;
static real *pm_fast_local=NULL,*pm_fast_global=NULL;
static int pm_fast_nr=0,pm_fast_total=0,pm_fast_audit_step=-1;
static void pm_fast_release(void);
static int pm_nc=0,pm_nt=0,pm_nf=0,pm_nlc=0,pm_nlf=0,pm_ne=0;
static int pm_ready=0,pm_cache_valid=0,pm_cache_step=-1,pm_cache_iter=-1;
static int pm_fault=0;static char pm_fault_text[256]="";
static int pm_boundary_notice=0;
/* Preparation creates a single next-interval predictor, not future history.
 * A local early reader records consumption; the first Adjust decides
 * globally whether that predictor must remain frozen for the interval. */
static int pm_bridge_pending=0,pm_bridge_used=0,pm_bridge_locked=0;
static int pm_bridge_base_step=-1,pm_adjust_step=-1,pm_seen_step=-1;
static int pm_committed_step=-1;
static double pm_bridge_base_time=-1.0,pm_seen_time=-1.0;
static void pm_prepare_resume_bridge(Domain *d);
static void pm_refresh_bridge_heat(void);
static void pm_deposit_bridge_births(void);
static void pm_check_bridge_phase(void);
static double pm_last_commit=-1.0,pm_cache_time=-1.0,pm_cache_dt=0.0;
static double pm_heat_net_W=0.0,pm_heat_throughput_W=0.0,pm_heat_max_dT=0.0;
static double pm_Rb=0.0,pm_RbU=0.0,pm_acc=0.0,pm_aspect=0.0;
static void pm_physics_update(Domain *d,double when,int step,double dt);
static void pm_physics_start(Domain *d,int resume);
static void pm_physics_commit(void);
static void pm_report(void);
static int pm_rank(void)
{
#if RP_NODE
 return myid;
#else
 return 0;
#endif
}
static int pm_ranks(void)
{
#if RP_NODE
 return compute_node_count;
#else
 return 1;
#endif
}
static void pm_die(const char *s)
{if(!pm_fault){strncpy(pm_fault_text,s,255);pm_fault_text[255]='\0';}pm_fault=1;}
static int pm_all_ok(int ok)
{
#if RP_NODE
 return PRF_GILOW1(ok);
#else
 return ok;
#endif
}
static int pm_gate(const char *stage)
{
 if(pm_all_ok(!pm_fault))return 1;
 pm_cache_valid=0;pm_ready=0;
 if(pm_fault)Message("[PM-P rank %d] %s: %s\n",pm_rank(),stage,pm_fault_text);
#if RP_NODE
 PRF_GSYNC();
#endif
 Error("[PM-P] Collective stop at %s. Fix the cause, reload data and start/resume.\n",stage);
 return 0;
}
static int pm_owned(cell_t c,Thread *t)
{
#if RP_NODE
 return C_PART(c,t)==myid;
#else
 (void)c;(void)t;return 1;
#endif
}
static int pm_has_udm(Thread *t)
{return t!=NULL&&N_UDM>=PM_UDM_COUNT&&NNULLP(THREAD_STORAGE(t,SV_UDM_I));}
static int pm_clock_equal(double a,double b,double dt)
{
 double tol=pm_min(64.0*DBL_EPSILON*pm_max(1.0,pm_max(fabs(a),fabs(b))),1.0e-7*dt);
 return pm_finite(a)&&pm_finite(b)&&pm_finite(dt)&&dt>0.0&&fabs(a-b)<=tol;
}
/* No mesh access, history writes or collectives: safe read-event invalidation.
 * Loading an earlier data file never reuses static pointers/flags from a
 * later run. *_resume must rebuild and validate against the loaded history. */
static void pm_invalidate_runtime(void)
{
 pm_ready=pm_cache_valid=0;pm_cache_step=pm_cache_iter=-1;
 pm_cache_time=-1.0;pm_cache_dt=0.0;pm_last_commit=-1.0;
 pm_bridge_pending=pm_bridge_used=pm_bridge_locked=0;
 pm_bridge_base_step=pm_adjust_step=pm_seen_step=pm_committed_step=-1;
 pm_bridge_base_time=pm_seen_time=-1.0;
}
static void pm_free_mesh(void)
{
 pm_fast_release();
 free(pm_cells);free(pm_faces);free(pm_neighbors);free(pm_queue);
 free(pm_lc);free(pm_lf);free(pm_saved_edges);
 pm_cells=NULL;pm_faces=NULL;pm_neighbors=NULL;pm_queue=NULL;
 pm_lc=NULL;pm_lf=NULL;pm_saved_edges=NULL;
 pm_nc=pm_nt=pm_nf=pm_ne=pm_nlc=pm_nlf=0;
 pm_ready=pm_cache_valid=0;pm_cache_step=pm_cache_iter=-1;
 pm_boundary_notice=0;pm_invalidate_runtime();
}
/* Called only by synchronized hooks. Zero-owner ranks still participate. */
static real *pm_gather(real *local,int n,int width,int cap,int *total)
{
 int r,k,off=0,nn=pm_ranks(),rank=pm_rank(),*counts;
 real *all;
 counts=(int*)calloc((size_t)nn,sizeof(int));
 if(!counts)pm_die("Count allocation failed.");
 if(!pm_gate("gather count allocation")){free(counts);return NULL;}
 counts[rank]=n;
#if RP_NODE
 if(rank==0){for(r=1;r<nn;r++)PRF_CRECV_INT(r,counts+r,1,5610);}
 else PRF_CSEND_INT(0,counts+rank,1,5610);
 if(rank==0){for(r=1;r<nn;r++)PRF_CSEND_INT(r,counts,nn,5611);}
 else PRF_CRECV_INT(0,counts,nn,5611);
#endif
 for(r=0;r<nn;r++){
  if(counts[r]<0||counts[r]>cap||off>cap-counts[r])pm_die("Global packet cap exceeded.");
  if(!pm_fault)off+=counts[r];
 }
 if(width<1||off>INT_MAX/width)pm_die("MPI count overflow.");
 if(!pm_gate("gather size validation")){free(counts);return NULL;}
 *total=off;all=(real*)calloc((size_t)(off?off:1)*(size_t)width,sizeof(real));
 if(!all)pm_die("Global packet allocation failed.");
 if(!pm_gate("gather packet allocation")){free(counts);free(all);return NULL;}
 off=0;
 for(r=0;r<nn;r++){
  k=counts[r]*width;
  if(r==0&&rank==0&&k)memcpy(all,local,(size_t)k*sizeof(real));
#if RP_NODE
  if(r>0&&k){
   if(rank==r)PRF_CSEND_REAL(0,local,k,5612);
   if(rank==0)PRF_CRECV_REAL(r,all+off*width,k,5612);
  }
#endif
  off+=counts[r];
 }
#if RP_NODE
 if(rank==0){for(r=1;r<nn;r++)if(off)PRF_CSEND_REAL(r,all,off*width,5613);}
 else if(off)PRF_CRECV_REAL(0,all,off*width,5613);
#endif
 free(counts);return all;
}
static int pm_keycmp(const double *a,const double *b,int n)
{int k;for(k=0;k<n;k++){if(a[k]<b[k])return -1;if(a[k]>b[k])return 1;}return 0;}
static int pm_cellcmp(const void *a,const void *b)
{return pm_keycmp((const double*)a,(const double*)b,4);}
static int pm_edgecmp(const void *a,const void *b)
{return pm_keycmp((const double*)a,(const double*)b,PM_EW);}
static int pm_facetcmp(const void *a,const void *b)
{return pm_keycmp((const double*)a,(const double*)b,3);}
/* Cell key order: fluid cells first, then solids, each sorted zone/x/y. */
static int pm_find(int fluid,int zone,double x,double y)
{
 int lo=0,hi=pm_nt-1,m,cmp;double a[4],b[4];
 a[0]=fluid?0.0:1.0;a[1]=zone;a[2]=x;a[3]=y;
 while(lo<=hi){m=lo+(hi-lo)/2;b[0]=pm_cells[m].fluid?0.0:1.0;
  b[1]=pm_cells[m].zone;b[2]=pm_cells[m].x;b[3]=pm_cells[m].y;
  cmp=pm_keycmp(a,b,4);if(!cmp)return m;if(cmp<0)hi=m-1;else lo=m+1;
 }return -1;
}
static int pm_index(cell_t c,Thread *t)
{real x[ND_ND];C_CENTROID(x,c,t);return pm_find(FLUID_THREAD_P(t),THREAD_ID(t),x[0],x[1]);}
static int pm_other(cell_t c,Thread *t,face_t f,Thread *ft,cell_t *cn,Thread **tn)
{
 if(BOUNDARY_FACE_THREAD_P(ft))return 0;
 if(THREAD_T0(ft)==t&&F_C0(f,ft)==c){*cn=F_C1(f,ft);*tn=THREAD_T1(ft);}
 else if(THREAD_T1(ft)==t&&F_C1(f,ft)==c){*cn=F_C0(f,ft);*tn=THREAD_T0(ft);}
 else return 0;
 return *tn!=NULL&&FLUID_THREAD_P(*tn);
}
static int pm_selected(int id,int *solid)
{
 int i;for(i=0;i<PM_WALL_COUNT;i++){
  if(id==pm_wall_ids[i]){*solid=0;return i;}
  if(id==pm_shadow_ids[i]){*solid=1;return i;}
 }return -1;
}
/* Repack owned geometry each synchronized call: fixed topology, ownership,
 * conformality and exact key invariants are checked, not silently assumed. */
static int pm_collect_full(Domain *d,int build)
{
 Thread *t,*ft,*tn,*tl,*tv;cell_t c,cn;face_t f;int nc=0,ne=0,nf=0,i,j,k,n,s,solid,pair;
 int gc=0,ge=0,gf=0,idx,ci,si,match,best,fc=0,badfields=0,wallcounts[PM_WALL_COUNT]={0};
 real *lc=NULL,*le=NULL,*lf=NULL,*ac=NULL,*ae=NULL,*af=NULL,*v;
 real x[ND_ND],a[ND_ND],xn[ND_ND];
 double x0,y0,x1,y1,tri,area,vol,am,dx,dy,dist;
 if(!d||!Data_Valid_P()||N_UDM<PM_UDM_COUNT)pm_die("Initialize and patch first; allocate 64 GLOBAL cell/face UDMs.");
 if(!pm_gate("collect precondition"))return 0;
 thread_loop_c(t,d){
  if(!FLUID_THREAD_P(t)&&!SOLID_THREAD_P(t))continue;
  begin_c_loop_int(c,t){
   if(!pm_owned(c,t)){pm_die("Interior cell is not locally owned.");continue;}
   nc++;
   if(!pm_has_udm(t))pm_die("Missing UDM storage on an owned fluid/solid cell thread.");
   if(FLUID_THREAD_P(t)){
    if(THREAD_SUB_THREADS(t)==NULL)pm_die("Fluid must be a mixture thread with two phases.");
    c_face_loop(c,t,n){f=C_FACE(c,t,n);ft=C_FACE_THREAD(c,t,n);
     if(pm_other(c,t,f,ft,&cn,&tn))ne++;
    }
   }
  }end_c_loop_int(c,t)
 }
 thread_loop_f(t,d){
  pair=pm_selected(THREAD_ID(t),&solid);if(pair<0)continue;
  if(!BOUNDARY_FACE_THREAD_P(t)||THREAD_T0(t)==NULL){pm_die("Selected wall is not a boundary.");continue;}
  begin_f_loop(f,t){if(pm_owned(F_C0(f,t),THREAD_T0(t))){
   nf++;if(!pm_has_udm(t))pm_die("Missing selected owner face UDM storage.");
  }}end_f_loop(f,t)
 }
 if(nc>PM_MAX_CELLS||ne>PM_MAX_CELLS*PM_MAX_NEIGHBORS||nf>2*PM_MAX_WALL_FACES)pm_die("Local packet cap exceeded.");
 if(!build&&(nc!=pm_nlc||nf!=pm_nlf))pm_die("Partition or local mesh changed; save data then resume on the new fixed partition.");
 if(!pm_gate("local geometry counts"))return 0;
 lc=(real*)calloc((size_t)(nc?nc:1)*PM_CW,sizeof(real));
 le=(real*)calloc((size_t)(ne?ne:1)*PM_EW,sizeof(real));
 lf=(real*)calloc((size_t)(nf?nf:1)*PM_FW,sizeof(real));
 if(build){
  pm_lc=(PMLocalCell*)calloc((size_t)(nc?nc:1),sizeof(PMLocalCell));
  pm_lf=(PMLocalFace*)calloc((size_t)(nf?nf:1),sizeof(PMLocalFace));
  pm_nlc=nc;pm_nlf=nf;
 }
 if(!lc||!le||!lf||!pm_lc||!pm_lf)pm_die("Local packet allocation failed.");
 if(!pm_gate("local allocation"))goto done;
 i=j=k=0;
 thread_loop_c(t,d){
  if(!FLUID_THREAD_P(t)&&!SOLID_THREAD_P(t))continue;
  begin_c_loop_int(c,t){
   v=lc+i*PM_CW;C_CENTROID(x,c,t);
   if(build){pm_lc[i].c=c;pm_lc[i].t=t;}
   else if(pm_lc[i].c!=c||pm_lc[i].t!=t)pm_die("Local cell ordering changed.");
   v[0]=FLUID_THREAD_P(t)?0:1;v[1]=THREAD_ID(t);v[2]=x[0];v[3]=x[1];v[4]=C_VOLUME(c,t);
   v[6]=C_T(c,t);v[10]=FLUID_THREAD_P(t)?0.0:C_K_L(c,t);v[14]=pm_rank();
   area=vol=0.0;
   c_face_loop(c,t,n){
    f=C_FACE(c,t,n);ft=C_FACE_THREAD(c,t,n);
    if(F_NNODES(f,ft)!=2){pm_die("Only 2-node edges are supported.");continue;}
    x0=NODE_X(F_NODE(f,ft,0));y0=NODE_Y(F_NODE(f,ft,0));
    x1=NODE_X(F_NODE(f,ft,1));y1=NODE_Y(F_NODE(f,ft,1));
    tri=0.5*fabs((x0-x[0])*(y1-x[1])-(x1-x[0])*(y0-x[1]));
    area+=tri;vol+=tri*(x[1]+y0+y1)/3.0;
    if(FLUID_THREAD_P(t)&&pm_other(c,t,f,ft,&cn,&tn)){
     real *e=le+j++*PM_EW;C_CENTROID(xn,cn,tn);
     e[0]=THREAD_ID(t);e[1]=x[0];e[2]=x[1];e[3]=THREAD_ID(tn);e[4]=xn[0];e[5]=xn[1];
    }
   }
   if(area<=0.0||v[4]<=0.0||x[1]<0.0||fabs(vol-v[4])>1.0e-6*v[4])pm_die("Convex one-radian axisymmetric volume check failed (planar 2-D unsupported).");
   v[5]=sqrt(area);
   if(FLUID_THREAD_P(t)){
    tl=THREAD_SUB_THREAD(t,PM_LIQUID_INDEX);tv=THREAD_SUB_THREAD(t,PM_VAPOR_INDEX);
    if(tl==NULL||tv==NULL){pm_die("Require liquid phase 0, vapor phase 1.");}
    else{
     v[7]=C_VOF(c,tv);v[8]=C_R(c,tl);v[9]=C_R(c,tv);v[10]=C_K_L(c,tl);
     v[11]=C_K_L(c,tv);v[12]=C_MU_L(c,tl);v[13]=C_P(c,t)+pm_operating_pressure;
    }
   }
   for(s=0;s<PM_CW;s++)if(!pm_finite(v[s]))pm_die("Nonfinite owned-cell packet.");
   i++;
  }end_c_loop_int(c,t)
 }
 thread_loop_f(t,d){
  pair=pm_selected(THREAD_ID(t),&solid);if(pair<0)continue;
  begin_f_loop(f,t){
   if(!pm_owned(F_C0(f,t),THREAD_T0(t)))continue;
   v=lf+k*PM_FW;C_CENTROID(x,F_C0(f,t),THREAD_T0(t));
   v[0]=THREAD_ID(t);F_CENTROID(xn,f,t);v[1]=xn[0];v[2]=xn[1];
   v[3]=THREAD_ID(THREAD_T0(t));v[4]=x[0];v[5]=x[1];v[6]=solid;
   F_AREA(a,f,t);am=sqrt(a[0]*a[0]+a[1]*a[1]);
   if(am<=0.0){pm_die("Zero selected wall area.");am=1.0;}
   v[7]=am;v[8]=a[0]/am;v[9]=a[1]/am;
   if(!!FLUID_THREAD_P(THREAD_T0(t))==!!solid)pm_die("Wrong fluid/solid side in configured wall IDs.");
   if(THREAD_SHADOW(t)==NULL||THREAD_ID(THREAD_SHADOW(t))!=(solid?pm_wall_ids[pair]:pm_shadow_ids[pair]))pm_die("Configured wall-shadow pairing is not the Fluent shadow pairing.");
   for(s=20;s<PM_UDM_COUNT;s++)v[10+s-20]=solid?0.0:F_UDMI(f,t,s);
   if(build){pm_lf[k].f=f;pm_lf[k].t=t;pm_lf[k].solid=solid;}
   else if(pm_lf[k].f!=f||pm_lf[k].t!=t)pm_die("Local face ordering changed.");
   for(s=0;s<10;s++)if(!pm_finite(v[s]))pm_die("Nonfinite owned-face geometry.");
   k++;
  }end_f_loop(f,t)
 }
 if(i!=nc||j!=ne||k!=nf)pm_die("Owner packet count mismatch.");
 if(!pm_gate("owner packet extraction"))goto done;
 ac=pm_gather(lc,nc,PM_CW,PM_MAX_CELLS,&gc);if(!ac)goto done;
 ae=pm_gather(le,ne,PM_EW,PM_MAX_CELLS*PM_MAX_NEIGHBORS,&ge);if(!ae)goto done;
 af=pm_gather(lf,nf,PM_FW,2*PM_MAX_WALL_FACES,&gf);if(!af)goto done;
 qsort(ac,(size_t)gc,PM_CW*sizeof(real),pm_cellcmp);
 qsort(ae,(size_t)ge,PM_EW*sizeof(real),pm_edgecmp);
 qsort(af,(size_t)gf,PM_FW*sizeof(real),pm_facetcmp);
 for(i=0;i<gc;i++){
  if(i&&pm_cellcmp(ac+(i-1)*PM_CW,ac+i*PM_CW)==0)pm_die("Duplicate owner cell key (coincident centroids unsupported).");
  if(ac[i*PM_CW]==0.0)fc++;
 }
 if(gc<1||fc<1||gf<2||gf%2)pm_die("Global fluid/solid/wall count invalid.");
 if(build){
  pm_nt=gc;pm_nc=fc;pm_ne=ge;pm_nf=gf/2;
  pm_cells=(PMCell*)calloc((size_t)gc,sizeof(PMCell));
  pm_faces=(PMFace*)calloc((size_t)pm_nf,sizeof(PMFace));
  pm_queue=(int*)calloc((size_t)fc,sizeof(int));
  pm_neighbors=(int*)calloc((size_t)(ge?ge:1),sizeof(int));
  pm_saved_edges=(real*)calloc((size_t)(ge?ge:1)*PM_EW,sizeof(real));
  if(!pm_cells||!pm_faces||!pm_queue||!pm_neighbors||!pm_saved_edges)pm_die("Global graph allocation failed.");
 }else if(gc!=pm_nt||fc!=pm_nc||ge!=pm_ne||gf!=2*pm_nf)pm_die("Global geometry count changed.");
 if(!pm_gate("global geometry allocation"))goto done;
 for(i=0;i<gc;i++){
  PMCell *p=&pm_cells[i];v=ac+i*PM_CW;
  if(build){p->fluid=v[0]==0.0;p->zone=(int)v[1];p->x=v[2];p->y=v[3];p->V=v[4];p->h=v[5];p->first=-1;}
  else if(p->zone!=(int)v[1]||p->x!=v[2]||p->y!=v[3]||p->V!=v[4]||p->h!=v[5])pm_die("Fixed cell geometry/key changed.");
  if(build)p->owner=(int)v[14];
  else if(p->owner!=(int)v[14])pm_die("Fixed cell owner rank changed; reload and resume.");
  p->T=v[6];p->kl=v[10];
  if(p->fluid){
   p->av=v[7];p->rl=v[8];p->rv=v[9];p->kv=v[11];p->mu=v[12];p->p=v[13];
   if(p->av< -1.0e-7||p->av>1.0000001||p->T<273.16||p->T>647.096||p->rl<=0||p->rv<=0||p->kl<=0||p->kv<=0||p->mu<=0){
    if(pm_rank()==0&&badfields<8)Message("[PM-P FIELD-R2] owner=%d zone=%d x=%.17g r=%.17g T=%.17g av=%.17g rhol=%.17g rhov=%.17g kl=%.17g kv=%.17g mul=%.17g pabs=%.17g\n",
     (int)v[14],p->zone,p->x,p->y,p->T,p->av,p->rl,p->rv,p->kl,p->kv,p->mu,p->p);
    badfields++;pm_die("Invalid fluid fields or water temperature outside saturation correlation range; see FIELD-R2.");
   }
   p->av=pm_clip(p->av,0.0,1.0);p->Ts=pm_tsat(p->p);
   if(p->Ts<=0)pm_die("Invalid absolute pressure for water saturation.");
  }else if(p->kl<=0.0)pm_die("Invalid solid conductivity.");
 }
 if(!pm_gate("global owner fields"))goto done;
 if(build){
  k=0;
  for(i=0;i<pm_nc;i++){
   PMCell *p=&pm_cells[i];p->off=k;p->nn=0;
   while(k<ge&&ae[k*PM_EW]==p->zone&&ae[k*PM_EW+1]==p->x&&ae[k*PM_EW+2]==p->y){
    v=ae+k*PM_EW;idx=pm_find(1,(int)v[3],v[4],v[5]);
    if(idx<0||idx==i)pm_die("Unmapped/self fluid adjacency: periodic/nonconformal connection unsupported.");
    pm_neighbors[k++]=idx;p->nn++;
   }
   if(p->nn>PM_MAX_NEIGHBORS)pm_die("Neighbor cap exceeded.");
  }
  if(k!=ge)pm_die("Fluid adjacency owner key missing.");
  memcpy(pm_saved_edges,ae,(size_t)ge*PM_EW*sizeof(real));
  if(!pm_gate("global graph resolution"))goto done;
  for(i=0;i<pm_nc;i++)for(n=0;n<pm_cells[i].nn;n++){
   j=pm_neighbors[pm_cells[i].off+n];match=0;
   for(s=0;s<pm_cells[j].nn;s++)if(pm_neighbors[pm_cells[j].off+s]==i)match++;
   if(match<1)pm_die("Non-reciprocal fluid adjacency.");
  }
 }else if(memcmp(pm_saved_edges,ae,(size_t)ge*PM_EW*sizeof(real))!=0)pm_die("Fluid topology changed.");
 k=0;
 for(i=0;i<gf;i++){
  v=af+i*PM_FW;if(v[6]!=0.0)continue;
  pair=pm_selected((int)v[0],&solid);wallcounts[pair]++;
  ci=pm_find(1,(int)v[3],v[4],v[5]);match=0;best=-1;
  for(j=0;j<gf;j++){
   real *b=af+j*PM_FW;if(b[0]!=pm_shadow_ids[pair]||b[6]!=1.0)continue;
   dx=v[1]-b[1];dy=v[2]-b[2];
   if(dx*dx+dy*dy<=PM_GEOM_TOL*PM_GEOM_TOL&&fabs(v[7]-b[7])<=1.0e-7*v[7]&&v[8]*b[8]+v[9]*b[9]<-0.999999){match++;best=j;}
  }
  if(match!=1||ci<0||k>=pm_nf){pm_die("Wall/shadow requires a unique cross-rank conformal match.");continue;}
  si=pm_find(0,(int)af[best*PM_FW+3],af[best*PM_FW+4],af[best*PM_FW+5]);
  if(si<0){pm_die("Shadow solid owner key missing.");continue;}
  if(build){
   PMFace *w=&pm_faces[k];PMCell *p=&pm_cells[ci],*sp=&pm_cells[si];
   w->wall=(int)v[0];w->shadow=pm_shadow_ids[pair];w->ci=ci;w->si=si;
   p->heat_required=1;sp->heat_required=1;
   w->x=v[1];w->y=v[2];w->A=v[7];w->nx=v[8];w->ny=v[9];
   dx=p->x-w->x;dy=p->y-w->y;dist=sqrt(dx*dx+dy*dy);w->df=fabs(dx*w->nx+dy*w->ny);
   if(dist<=0.0||w->df<PM_MIN_NORMAL_DISTANCE_RATIO*dist)pm_die("Skew fluid wall cell: normal heat path invalid.");
   dx=sp->x-w->x;dy=sp->y-w->y;dist=sqrt(dx*dx+dy*dy);w->ds=fabs(dx*w->nx+dy*w->ny);
   if(dist<=0.0||w->ds<PM_MIN_NORMAL_DISTANCE_RATIO*dist)pm_die("Skew solid wall cell: normal heat path invalid.");
   w->h=p->V/w->A;w->next=p->first;p->first=k;p->area+=w->A;
   for(s=20;s<PM_UDM_COUNT;s++)w->hist[s]=v[10+s-20];
  }else{
   PMFace *w=&pm_faces[k];
   if(w->wall!=(int)v[0]||w->ci!=ci||w->si!=si||w->x!=v[1]||w->y!=v[2]||w->A!=v[7]||w->nx!=v[8]||w->ny!=v[9])pm_die("Fixed wall geometry changed.");
   for(s=20;s<PM_UDM_COUNT;s++)if(w->hist[s]!=v[10+s-20])pm_die("Owner face history changed outside this UDF; reload then resume.");
  }
  /* Mark the matched shadow; a second fluid face cannot claim it. */
  if(af[best*PM_FW+6]!=1.0)pm_die("Shadow face claimed twice.");
  af[best*PM_FW+6]=2.0;k++;
 }
 for(i=0;i<PM_WALL_COUNT;i++)if(wallcounts[i]<1)pm_die("Configured wall missing globally.");
 for(i=0;i<gf;i++)if(af[i*PM_FW+6]==1.0)pm_die("Unmatched shadow face.");
 if(k!=pm_nf)pm_die("Wall pairing count mismatch.");
 if(!pm_gate("global wall/shadow graph"))goto done;
 if(build){
  for(i=0;i<pm_nlc;i++){
   pm_lc[i].gi=pm_index(pm_lc[i].c,pm_lc[i].t);
   if(pm_lc[i].gi<0)pm_die("Local owned cell is absent from global geometry.");
  }
  for(i=0;i<pm_nlf;i++){
   PMLocalFace *l=&pm_lf[i];F_CENTROID(x,l->f,l->t);match=0;l->gi=-1;
   for(j=0;j<pm_nf;j++){
    PMFace *w=&pm_faces[j];dx=x[0]-w->x;dy=x[1]-w->y;
    if(THREAD_ID(l->t)==(l->solid?w->shadow:w->wall)&&dx*dx+dy*dy<=PM_GEOM_TOL*PM_GEOM_TOL){l->gi=j;match++;}
   }if(match!=1)pm_die("Local selected face key is ambiguous.");
  }
 }
done:
 free(lc);free(le);free(lf);free(ac);free(ae);free(af);
 return !pm_fault;
}

/* FAST-R3: fixed-plan dynamic fields. Geometry/adjacency/wall mapping stays
 * exactly the one constructed and validated by pm_collect_full at prepare.
 * NO source callback enters any of these communication routines. */
static void pm_fast_release(void)
{
 free(pm_fast_order);free(pm_fast_counts);free(pm_fast_sizes);free(pm_fast_offsets);
 free(pm_fast_local);free(pm_fast_global);
 pm_fast_order=pm_fast_counts=pm_fast_sizes=pm_fast_offsets=NULL;
 pm_fast_local=pm_fast_global=NULL;pm_fast_nr=pm_fast_total=0;
 pm_fast_audit_step=-1;
}
static void pm_fast_profile_clear(void)
{memset(&pm_perf,0,sizeof(pm_perf));}
static void pm_fast_profile_print(void)
{
 if(pm_rank()!=0)return;
 Message("[PM-FAST R3] rank0 C-clock seconds (NOT a portable wall timer): fields=%.6g physics=%.6g pair=%.6g publish=%.6g end_checks_commit=%.6g.\n",
  pm_perf.fields,pm_perf.physics,pm_perf.pair,pm_perf.publish,pm_perf.commit);
 Message("[PM-FAST R3] collect calls fast=%.0f full/audit=%.0f; compact global replica=%.6g MB/call; fixed-Tsat calls=%.0f pressure-cache hits=%.0f (unused in fixed mode) psat endpoint calls=%.0f (rank0 counters). Normal steps: physics EACH Adjust; consumed first predictor: regular heat refresh only.\n",
  pm_perf.fast_calls,pm_perf.full_calls,(double)pm_fast_total*sizeof(real)/1.0e6,
  pm_perf.tsat_calls,pm_perf.tsat_hits,pm_perf.psat_calls);
}
static int pm_fast_prepare(void)
{
 int i,j,r,all=0,pos=0,rank=pm_rank(),nr=pm_ranks();real *keys=NULL,*gkeys=NULL;
 real x[ND_ND],a[ND_ND];
 unsigned char *seen=NULL;
 pm_fast_nr=nr;
 pm_fast_counts=(int*)calloc((size_t)nr,sizeof(int));
 pm_fast_sizes=(int*)calloc((size_t)nr,sizeof(int));
 pm_fast_offsets=(int*)calloc((size_t)nr,sizeof(int));
 pm_fast_order=(int*)calloc((size_t)pm_nt,sizeof(int));
 keys=(real*)calloc((size_t)(pm_nlc?pm_nlc:1),sizeof(real));
 seen=(unsigned char*)calloc((size_t)pm_nt,1);
 if(!pm_fast_counts||!pm_fast_sizes||!pm_fast_offsets||!pm_fast_order||!keys||!seen)
  pm_die("FAST plan allocation failed.");
 if(!pm_gate("FAST plan allocation"))goto done;
 for(i=0;i<pm_nt;i++) {
  r=pm_cells[i].owner;
  if(r<0||r>=nr){pm_die("Invalid global owner rank for FAST plan.");continue;}
  pm_fast_counts[r]++;
 }
 if(pm_fast_counts[rank]!=pm_nlc)pm_die("FAST owner count mismatch at prepare.");
 for(i=0;i<pm_nlc;i++)keys[i]=(real)pm_lc[i].gi;
 if(!pm_gate("FAST plan owner counts"))goto done;
 gkeys=pm_gather(keys,pm_nlc,1,PM_MAX_CELLS,&all);
 if(!gkeys)goto done;
 if(all!=pm_nt)pm_die("FAST permutation size mismatch.");
 if(!pm_gate("FAST permutation size"))goto done;
 for(r=0;r<nr;r++)for(i=0;i<pm_fast_counts[r];i++) {
  double value=gkeys[pos];
  if(!pm_finite(value)||value<0.0||value>=(double)pm_nt) {
   pm_die("Invalid FAST global cell key range.");pos++;continue;
  }
  j=(int)value;
  if(value!=(double)j) {
   pm_die("Invalid FAST global cell key.");pos++;continue;
  }
  if(seen[j]||pm_cells[j].owner!=r)pm_die("Duplicated or wrong-owner FAST key.");
  seen[j]=1;pm_fast_order[pos++]=j;
  pm_fast_sizes[r]+=pm_cells[j].fluid?9:2;
 }
 for(i=0;i<pm_nt;i++)if(!seen[i])pm_die("Missing FAST global cell key.");
 pm_fast_total=0;
 for(r=0;r<nr;r++){
  pm_fast_offsets[r]=pm_fast_total;
  if(pm_fast_sizes[r]<0||pm_fast_total>INT_MAX-pm_fast_sizes[r])
   pm_die("FAST field count overflow.");
  else pm_fast_total+=pm_fast_sizes[r];
 }
 if(!pm_gate("FAST permutation validation"))goto done;
 pm_fast_local=(real*)calloc((size_t)(pm_fast_sizes[rank]?pm_fast_sizes[rank]:1),sizeof(real));
 pm_fast_global=(real*)calloc((size_t)(pm_fast_total?pm_fast_total:1),sizeof(real));
 if(!pm_fast_local||!pm_fast_global)pm_die("FAST persistent field buffer allocation failed.");
 if(!pm_gate("FAST persistent buffers"))goto done;
 /* Cache each SIDE's observed metric, not the matched fluid-side metric:
  * full pairing permits a tiny geometric tolerance across a shadow. */
 for(i=0;i<pm_nlf;i++){
  PMLocalFace *l=&pm_lf[i];
  F_CENTROID(x,l->f,l->t);F_AREA(a,l->f,l->t);
  l->x=x[0];l->y=x[1];l->ax=a[0];l->ay=a[1];
  l->A=sqrt(a[0]*a[0]+a[1]*a[1]);
  l->c0=F_C0(l->f,l->t);l->t0=THREAD_T0(l->t);
 }
done:
 free(keys);free(gkeys);free(seen);return !pm_fault;
}
static int pm_fast_fluid_ok(const PMCell *p,const real *v)
{
 int j,ok=1;
 for(j=0;j<9;j++)if(!pm_finite(v[j]))ok=0;
 if(v[1]<-1.0e-7||v[1]>1.0000001||v[0]<273.16||v[0]>647.096||
    v[2]<=0.0||v[3]<=0.0||v[4]<=0.0||v[5]<=0.0||v[6]<=0.0||v[8]<=0.0)ok=0;
 if(!ok){
  if(!pm_fault)Message("[PM-FAST FIELD rank=%d] owner=%d zone=%d x=%.17g y=%.17g T=%.17g av=%.17g rhol=%.17g rhov=%.17g kl=%.17g kv=%.17g mul=%.17g pabs=%.17g Tsat=%.17g\n",
   pm_rank(),p->owner,p->zone,p->x,p->y,v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7],v[8]);
  pm_die("FAST invalid owned fluid fields / saturation input.");return 0;
 }
 return 1;
}
static double pm_fast_owner_tsat(const PMCell *p,double pressure)
{
 /* Constant mode: no exact-pressure Tsat cache is needed. This retains the
  * original pressure-validity guard even during FAST owner-field updates. */
 (void)p;
 return pm_tsat(pressure);
}
static int pm_collect_fast(Domain *d)
{
 int i=0,k=0,s,r,pos=0,n,rank=pm_rank(),nr=pm_ranks();
 Thread *t,*tl,*tv;cell_t c;face_t f;real x[ND_ND],a[ND_ND],*v;
 if(!d||!Data_Valid_P()||N_UDM<PM_UDM_COUNT||nr!=pm_fast_nr||
    !pm_fast_local||!pm_fast_global)pm_die("FAST plan not prepared or process count changed.");
 if(!pm_gate("FAST precondition"))return 0;
 /* Check CURRENT thread iteration order before dereferencing a cached
  * Thread pointer. No cell-face walk, triangulation, sort or allocation.
  * Full topology audit remains available and periodic by default. */
 thread_loop_c(t,d){
  if(!FLUID_THREAD_P(t)&&!SOLID_THREAD_P(t))continue;
  begin_c_loop_int(c,t){
   PMCell *p;
   if(i>=pm_nlc){pm_die("FAST local cell count increased; fixed mesh required.");continue;}
   if(pm_lc[i].c!=c||pm_lc[i].t!=t){
    pm_die("FAST local cell/thread order changed; reload and resume on fixed mesh.");i++;continue;
   }
   p=&pm_cells[pm_lc[i++].gi];
   if(!pm_owned(c,t)||p->owner!=rank||p->zone!=THREAD_ID(t)||
      !!p->fluid!=!!FLUID_THREAD_P(t)||!pm_has_udm(t)){
    pm_die("FAST cell owner/type/UDM changed.");continue;
   }
   C_CENTROID(x,c,t);
   if(x[0]!=p->x||x[1]!=p->y||C_VOLUME(c,t)!=p->V){
    pm_die("FAST cell geometry changed; moving/adaptive mesh unsupported.");continue;
   }
   v=pm_fast_local+pos;v[0]=C_T(c,t);
   if(p->fluid){
    if(THREAD_SUB_THREADS(t)==NULL){pm_die("FAST missing mixture subthreads.");continue;}
    tl=THREAD_SUB_THREAD(t,PM_LIQUID_INDEX);tv=THREAD_SUB_THREAD(t,PM_VAPOR_INDEX);
    if(!tl||!tv){pm_die("FAST missing liquid/vapor subthread.");continue;}
    v[1]=C_VOF(c,tv);v[2]=C_R(c,tl);v[3]=C_R(c,tv);
    v[4]=C_K_L(c,tl);v[5]=C_K_L(c,tv);v[6]=C_MU_L(c,tl);
    v[7]=C_P(c,t)+pm_operating_pressure;
    v[8]=pm_fast_owner_tsat(p,v[7]);
    pm_fast_fluid_ok(p,v);pos+=9;
   }else{
    v[1]=C_K_L(c,t);
    if(!pm_finite(v[0])||!pm_finite(v[1])||v[1]<=0.0)
     pm_die("FAST invalid solid field.");
    pos+=2;
   }
  }end_c_loop_int(c,t)
 }
 if(i!=pm_nlc||pos!=pm_fast_sizes[rank])pm_die("FAST cell/field packet count mismatch.");
 thread_loop_f(t,d){
  int solid,pair=pm_selected(THREAD_ID(t),&solid);
  if(pair<0)continue;
  if(!BOUNDARY_FACE_THREAD_P(t)||!THREAD_T0(t)){
   pm_die("FAST selected wall no longer a boundary.");continue;
  }
  begin_f_loop(f,t){
   PMFace *w;PMLocalFace *l;
   if(!pm_owned(F_C0(f,t),THREAD_T0(t)))continue;
   if(k>=pm_nlf){pm_die("FAST wall count increased.");continue;}
   l=&pm_lf[k++];
   if(l->f!=f||l->t!=t||l->solid!=solid){
    pm_die("FAST wall order changed.");continue;
   }
   w=&pm_faces[l->gi];F_CENTROID(x,f,t);F_AREA(a,f,t);
   if(!pm_has_udm(t)||x[0]!=l->x||x[1]!=l->y||
      a[0]!=l->ax||a[1]!=l->ay||F_C0(f,t)!=l->c0||THREAD_T0(t)!=l->t0||
      !THREAD_SHADOW(t)||THREAD_ID(THREAD_SHADOW(t))!=(solid?w->wall:w->shadow)){
    pm_die("FAST fixed wall geometry/pair/UDM changed.");continue;
   }
   if(!solid)for(s=20;s<PM_UDM_COUNT;s++)
    if(w->hist[s]!=F_UDMI(f,t,s))pm_die("Owner face history changed outside UDF; reload then resume.");
  }end_f_loop(f,t)
 }
 if(k!=pm_nlf)pm_die("FAST wall count decreased.");
 /* Faults are checked collectively BEFORE any variable-size messages.
  * Zero-owner ranks still take all gates and the tree broadcast. */
 if(!pm_gate("FAST owner packing / geometry / history"))return 0;
#if RP_NODE
 if(rank==0){
  if(pm_fast_sizes[0])memcpy(pm_fast_global,pm_fast_local,(size_t)pm_fast_sizes[0]*sizeof(real));
  for(r=1;r<nr;r++)if(pm_fast_sizes[r])
   PRF_CRECV_REAL(r,pm_fast_global+pm_fast_offsets[r],pm_fast_sizes[r],5670);
 }else if(pm_fast_sizes[rank])
  PRF_CSEND_REAL(0,pm_fast_local,pm_fast_sizes[rank],5670);
#if PM_FAST_TREE_BCAST
 for(n=1;n<nr;n*=2){
  if(rank<n&&rank+n<nr)PRF_CSEND_REAL(rank+n,pm_fast_global,pm_fast_total,5671);
  else if(rank>=n&&rank<2*n)PRF_CRECV_REAL(rank-n,pm_fast_global,pm_fast_total,5671);
 }
#else
 if(rank==0){
  for(r=1;r<nr;r++)PRF_CSEND_REAL(r,pm_fast_global,pm_fast_total,5671);
 }else PRF_CRECV_REAL(0,pm_fast_global,pm_fast_total,5671);
#endif
#else
 memcpy(pm_fast_global,pm_fast_local,(size_t)pm_fast_total*sizeof(real));
#endif
 pos=0;
 for(i=0;i<pm_nt;i++){
  PMCell *p=&pm_cells[pm_fast_order[i]];v=pm_fast_global+pos;
  p->T=v[0];
  if(p->fluid){
   if(!pm_fast_fluid_ok(p,v)){pos+=9;continue;}
   p->av=pm_clip(v[1],0.0,1.0);p->rl=v[2];p->rv=v[3];p->kl=v[4];
   p->kv=v[5];p->mu=v[6];p->p=v[7];p->Ts=v[8];pos+=9;
  }else{
   p->kl=v[1];pos+=2;
   if(!pm_finite(p->T)||!pm_finite(p->kl)||p->kl<=0.0)pm_die("FAST invalid received solid field.");
  }
 }
 pm_perf.fast_calls+=1.0;
 return pm_gate("FAST received fields");
}
static int pm_collect(Domain *d,int build)
{
 int ok;double started=pm_fast_clock();
 if(build){
  pm_perf.full_calls+=1.0;ok=pm_collect_full(d,1);
  if(ok)ok=pm_fast_prepare();
 }else{
#if PM_FAST_FIELDS
#if PM_FAST_AUDIT_EVERY_STEPS > 0
  if(PM_FAST_AUDIT_EVERY_STEPS>0&&N_TIME%PM_FAST_AUDIT_EVERY_STEPS==0&&pm_fast_audit_step!=N_TIME){
   pm_fast_audit_step=N_TIME;pm_perf.full_calls+=1.0;ok=pm_collect_full(d,0);
  }else ok=pm_collect_fast(d);
#else
  ok=pm_collect_fast(d);
#endif
#else
  pm_perf.full_calls+=1.0;ok=pm_collect_full(d,0);
#endif
 }
 pm_perf.fields+=pm_fast_clock()-started;return ok;
}
static void pm_fast_snapshot(real *out)
{
 int i;for(i=0;i<pm_nt;i++){
  PMCell *p=&pm_cells[i];real *v=out+9*i;
  v[0]=p->T;v[1]=p->av;v[2]=p->rl;v[3]=p->rv;v[4]=p->kl;
  v[5]=p->kv;v[6]=p->mu;v[7]=p->p;v[8]=p->Ts;
 }
}
static void pm_fast_verify(Domain *d)
{
 int i,j;real *before=NULL,*after=NULL;double maxdiff=0.0,tsdiff=0.0,stamp;
 if(!pm_ready)pm_die("Prepare matching start/resume before FAST verify.");
 if(!pm_gate("FAST verify readiness"))return;
 before=(real*)calloc((size_t)pm_nt*9,sizeof(real));
 after=(real*)calloc((size_t)pm_nt*9,sizeof(real));
 if(!before||!after)pm_die("FAST verify allocation failed.");
 if(!pm_gate("FAST verify allocation"))goto done;
 stamp=pm_fast_clock();
 if(!pm_collect_fast(d))goto done;
 pm_perf.fields+=pm_fast_clock()-stamp;
 pm_fast_snapshot(before);
 stamp=pm_fast_clock();pm_perf.full_calls+=1.0;
 if(!pm_collect_full(d,0))goto done;
 pm_perf.fields+=pm_fast_clock()-stamp;
 pm_fast_snapshot(after);
 for(i=0;i<pm_nt*9;i++){
  double diff=fabs(before[i]-after[i]);maxdiff=pm_max(maxdiff,diff);
  if(before[i]!=after[i])pm_die("FAST/full transport comparison differs on frozen owner fields.");
 }
 /* Constant-mode oracle: check EVERY replicated fluid-cell Tsat against
  * the configured fixed value. Do not compare with pressure-varying Tsat,
  * as that would incorrectly fail the intentionally modified physics. */
 if(pm_rank()==0)for(j=0;j<pm_nc;j++){
  double diff=fabs(pm_cells[j].Ts-PM_TSAT_FIXED_K);
  tsdiff=pm_max(tsdiff,diff);
  if(!pm_finite(pm_cells[j].Ts)||pm_cells[j].Ts!=PM_TSAT_FIXED_K)
   pm_die("FAST fixed Tsat differs from PM_TSAT_FIXED_K.");
 }
 if(!pm_gate("FAST verify transport / fixed saturation temperature"))goto done;
 if(pm_rank()==0)Message("[PM-FAST VERIFY] PASS (FIXED Tsat=%.14g K): frozen owner fields fast/full max difference=%.17g; fixed-Tsat max difference=%.17g K. No film history committed or source cache republished. This is NOT a Fluent time-marching validation.\n",PM_TSAT_FIXED_K,maxdiff,tsdiff);
done:
 free(before);free(after);
}

static void pm_publish(void)
{
 int i,s;for(i=0;i<pm_nlc;i++){
  PMLocalCell *l=&pm_lc[i];PMCell *p=&pm_cells[l->gi];
  for(s=20;s<PM_UDM_COUNT;s++)C_UDMI(l->c,l->t,s)=p->udm[s];
  C_UDMI(l->c,l->t,PC_INDEX)=l->gi+1;
 }
 for(i=0;i<pm_nlf;i++)if(!pm_lf[i].solid){
  PMLocalFace *l=&pm_lf[i];for(s=20;s<PM_UDM_COUNT;s++)F_UDMI(l->f,l->t,s)=pm_faces[l->gi].hist[s];
 }
}
static void pm_pair_energy(void)
{
 int i;double balance=0.0,absq=0.0;
 /* The REFERENCE source is paired exactly. Only the regular heat path is
  * locally implicit; film heat and film mass share the unchanged cache.
  * No source callback initiates an MPI collective or depletes film. */
 for(i=0;i<pm_nt;i++){
  pm_cells[i].energy=pm_cells[i].energy_diag=0.0;
 }
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];double power=w->q*w->A;
  double ka=w->regular_fraction*w->conductance*w->A;
  if(!pm_finite(power)||!pm_finite(ka)||ka<0.0){pm_die("Invalid semi-implicit wall heat coefficient.");return;}
  pm_cells[w->ci].energy+=power/pm_cells[w->ci].V;
  pm_cells[w->si].energy-=power/pm_cells[w->si].V;
  pm_cells[w->ci].energy_diag+=ka/pm_cells[w->ci].V;
  pm_cells[w->si].energy_diag+=ka/pm_cells[w->si].V;
  absq+=fabs(power);
 }
 for(i=0;i<pm_nt;i++){
  PMCell *p=&pm_cells[i];
  if(!pm_finite(p->energy)||!pm_finite(p->energy_diag)||p->energy_diag<0.0){pm_die("Nonfinite semi-implicit cell heat.");return;}
  p->udm[46]=p->energy;p->udm[47]=p->energy_diag;
  p->udm[48]=p->energy_Tref;p->udm[49]=p->energy;p->udm[50]=0.0;
  balance+=p->energy*p->V;
 }
 if(!pm_finite(balance)||fabs(balance)>1.0e-10*pm_max(absq,1.0e-20))pm_die("Paired cell heat balance failed.");
}
/* Called ONLY after synchronized end-step owner exchange. Every rank has
 * the same final owner fields and frozen reference coefficients. A finite
 * iteration changes the pair's sum by -sum K_i*(Tfinal_i-Tref_i)*V_i.
 * Reject appreciable net artificial heat BEFORE committing any film.
 * This is a reconstructed end-state coupling check, not a measurement of
 * Fluent's internally assembled matrix or a full-domain energy balance. */
static void pm_check_heat_end(void)
{
 int i;double net=0.0,through=0.0,largest=0.0,tol;
 for(i=0;i<pm_nt;i++){
  PMCell *p=&pm_cells[i];double change=p->T-p->energy_Tref;
  double source=p->energy-p->energy_diag*change;
  if(!pm_finite(source)||!pm_finite(change)){pm_die("Nonfinite accepted-state heat reconstruction.");return;}
  p->udm[49]=source;p->udm[50]=change;
  net+=source*p->V;through+=fabs(source)*p->V;
  if(p->heat_required)largest=pm_max(largest,fabs(change));
 }
 pm_heat_net_W=net*PM_AXISYM_FACTOR;
 pm_heat_throughput_W=0.5*through*PM_AXISYM_FACTOR;
 pm_heat_max_dT=largest;
 tol=PM_HEAT_BALANCE_ABS_TOL_W+PM_HEAT_BALANCE_REL_TOL*pm_heat_throughput_W;
 if(!pm_finite(pm_heat_net_W)||!pm_finite(tol)||fabs(pm_heat_net_W)>tol){
  if(pm_rank()==0)Message("[PM-P HEAT-R2] UNCONVERGED coupling: net=%.12g W throughput=%.12g W allowed=%.12g W max|Tfinal-Tref|=%.12g K. Increase inner convergence / reduce dt; film history NOT committed.\n",
   pm_heat_net_W,pm_heat_throughput_W,tol,largest);
  pm_die("End-step semi-implicit wall heat is not converged; see HEAT-R2. Reload valid data before retry.");
 }
}
static void pm_update(Domain *d)
{
 int i,used=0;double stamp;
 if(!pm_gate("previous callback status"))return;
 if(!pm_ready)pm_die("Execute matching lee_rfix_start/resume before iteration.");
 if(!pm_gate("Adjust readiness"))return;
 /* Only synchronized hooks may decide a global source-freeze policy.
  * Zero-wall and zero-fluid ranks still take every collective. */
 if(pm_bridge_pending){
  if(!pm_clock_equal((double)CURRENT_TIME,pm_cache_time,pm_cache_dt)||
     N_TIME!=pm_cache_step||
     fabs((double)CURRENT_TIMESTEP-pm_cache_dt)>1.0e-12*pm_cache_dt)
   pm_die("First resumed Adjust is outside its prepared next interval; set dt BEFORE lee_rfix_resume, and reload/resume after a rejected step.");
  if(!pm_gate("resume interval identity"))return;
  used=!pm_all_ok(!pm_bridge_used);
  pm_bridge_locked=used;pm_bridge_pending=0;
  if(pm_rank()==0)Message("[PM-RFIX] first Adjust: predictor consumed=%d; %s. step=%lld time=%.17g dt=%.17g\n",
   used,used?"freeze phase/film ONLY for this resumed interval":"normal per-Adjust physics",(long long)N_TIME,(double)CURRENT_TIME,pm_cache_dt);
  if(!used){pm_cache_valid=0;pm_cache_step=-1;}
 }
 if(!pm_collect(d,0)||!pm_gate("Adjust owner exchange"))return;
 /* Coverage is per physical interval, NOT per nonlinear iteration.
  * In particular, retain mass callbacks from explicit-VOF early readers. */
 if(pm_seen_step!=N_TIME||!pm_clock_equal(pm_seen_time,(double)CURRENT_TIME,(double)CURRENT_TIMESTEP)){
  for(i=0;i<pm_nt;i++)pm_cells[i].heat_seen=pm_cells[i].transfer_seen=0;
  pm_seen_step=N_TIME;pm_seen_time=(double)CURRENT_TIME;
 }
 stamp=pm_fast_clock();
 if(pm_bridge_locked)pm_refresh_bridge_heat();
 else pm_physics_update(d,(double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP);
 pm_perf.physics+=pm_fast_clock()-stamp;
 if(!pm_gate("Adjust physics"))return;
 stamp=pm_fast_clock();pm_pair_energy();pm_perf.pair+=pm_fast_clock()-stamp;
 if(!pm_gate("Adjust paired heat"))return;
 pm_adjust_step=N_TIME;
 stamp=pm_fast_clock();pm_publish();pm_perf.publish+=pm_fast_clock()-stamp;
}
static void pm_start(Domain *d,int resume)
{
 pm_fault=0;pm_fault_text[0]='\0';pm_free_mesh();
 if(!pm_collect(d,1)||!pm_gate("start/resume exchange"))return;
 pm_ready=1;pm_physics_start(d,resume);
 if(!pm_gate("start/resume physics"))return;
 pm_prepare_resume_bridge(d);
 if(!pm_gate("next-interval predictor"))return;
 pm_pair_energy();if(!pm_gate("start/resume heat"))return;pm_publish();
 pm_heat_net_W=pm_heat_throughput_W=pm_heat_max_dT=0.0;
 if(pm_rank()==0)Message("[PM-RFIX] %s; %s accepted t=%.17g step=%lld; next interval ends t=%.17g step=%d dt=%.17g. No history advanced. Set dt BEFORE preparation.\n",
  PM_RFIX_BUILD,resume?"RESUMED":"STARTED",(double)CURRENT_TIME,(long long)N_TIME,pm_cache_time,pm_cache_step,pm_cache_dt);
 if(pm_rank()==0)Message("[PM-FAST R3] AXISYMMETRIC; fixed-plan fields=%d tree-broadcast=%d full-audit every %d physical steps; constitutive formulas/history layout preserved; first-interval policy above. Run lee_rfix_fast_verify once while paused, then profile_reset before timing.\n",
  PM_FAST_FIELDS,PM_FAST_TREE_BCAST,PM_FAST_AUDIT_EVERY_STEPS);
 if(pm_rank()==0)Message("[PM-P HEAT-R2] Prepared %d fluid / %d total cells, %d physical wall faces on %d compute ranks. SEMI-IMPLICIT regular CELL heat; hook fluid AND solid sources. Lee fe=%.9g fc=%.9g s^-1.\n",pm_nc,pm_nt,pm_nf,pm_ranks(),(double)PM_LEE_FE,(double)PM_LEE_FC);
}
static int pm_require_cache(const char *caller)
{
 const char *reason=NULL;double dt=(double)CURRENT_TIMESTEP;int boundary=0;
 char detail[256];
 /* Iteration counters are solver bookkeeping, not source-cache epochs.
  * Identity uses the physical interval; a fresh matching Adjust is also
  * mandatory before commit. No silent arbitrary cross-step reuse. */
 if(!pm_ready||!pm_cache_valid)reason="not-prepared: run lee_rfix_resume after reading data";
 else if(!pm_finite(dt)||dt<=0.0||!pm_finite(pm_cache_dt)||pm_cache_dt<=0.0||
         fabs(dt-pm_cache_dt)>1.0e-12*pm_cache_dt)reason="dt-changed: set dt before resume";
 else {
  boundary=pm_bridge_pending&&strcmp(caller,"end")!=0&&N_TIME==pm_bridge_base_step&&
   pm_clock_equal((double)CURRENT_TIME,pm_bridge_base_time,dt);
  if(!boundary&&pm_cache_step!=N_TIME)reason="physical-step";
  else if(!boundary&&!pm_clock_equal(pm_cache_time,(double)CURRENT_TIME,dt))reason="physical-time";
 }
 if(reason){
  snprintf(detail,sizeof(detail),"%s %s reader=%s; iter=%d/%d step=%d/%lld t=%.17g/%.17g dt=%.9g/%.9g",
   PM_RFIX_BUILD,reason,caller,pm_cache_iter,N_ITER,pm_cache_step,(long long)N_TIME,
   pm_cache_time,(double)CURRENT_TIME,pm_cache_dt,dt);
  if(!pm_fault)Message("[PM-RFIX-CACHE rank=%d] %s\n",pm_rank(),detail);
  pm_die(detail);return 0;
 }
 if(pm_bridge_pending&&strcmp(caller,"end")!=0)pm_bridge_used=1;
 return 1;
}
static real pm_transfer(cell_t c,Thread *t,int from,int to,real *lf,real *lt)
{
 int i;if(lf)*lf=0.0;if(lt)*lt=0.0;
 if(!Data_Valid_P())return 0.0;
 if(!pm_require_cache("mass"))return 0.0;
 if(from!=PM_LIQUID_INDEX||to!=PM_VAPOR_INDEX){pm_die("Require exactly one liquid0 to vapor1 mechanism.");return 0.0;}
 i=pm_index(c,t);if(i<0||i>=pm_nc){pm_die("Unmapped transfer cell.");return 0.0;}
 if(pm_owned(c,t))pm_cells[i].transfer_seen=1;
 if(NNULLP(THREAD_STORAGE(t,SV_MT_DS_DP)))C_STORAGE_R(c,t,SV_MT_DS_DP)=0.0;
 return (real)(pm_cells[i].macro+pm_cells[i].ml);
}
static real pm_energy(cell_t c,Thread *t,real *derivative)
{
 int i;double temperature,source;*derivative=0.0;
 if(!Data_Valid_P())return 0.0;if(!pm_require_cache("energy"))return 0.0;
 i=pm_index(c,t);if(i<0){pm_die("Unmapped fluid/solid energy cell.");return 0.0;}
 /* Never read a remote/ghost solution field: only owner-cell sources are
  * assembled locally. Ghost inspection retains the reference value. */
 if(!pm_owned(c,t))return (real)pm_cells[i].energy;
 pm_cells[i].heat_seen=1;
 temperature=(double)C_T(c,t);
 /* Frozen opposite-side T, conductance and regular-time fraction. The
  * returned source and its local-temperature derivative are CONSISTENT.
  * Do not update the publication stamp, source cache, mass, or film here. */
 source=pm_cells[i].energy-pm_cells[i].energy_diag*(temperature-pm_cells[i].energy_Tref);
 if(!pm_finite(temperature)||!pm_finite(source)){
  pm_die("Nonfinite temperature/source in HEAT-R2 callback.");return 0.0;
 }
 *derivative=(real)(-pm_cells[i].energy_diag);
 return (real)source;
}
static void pm_heat_profile(Thread *t,int pos,int solid_side)
{
 face_t f;int s;
 if(pm_selected(THREAD_ID(t),&s)<0||s!=solid_side)pm_die("Zero-heat profile belongs only on configured wall/shadow IDs.");
 begin_f_loop(f,t){F_PROFILE(f,t,pos)=0.0;}end_f_loop(f,t)
}
static void pm_commit(void)
{
 int i;double stamp;
 if(!pm_gate("end-step callback status"))return;
 /* Fluent may call an end hook again while stopped. Never re-commit or
  * require a newly assembled source for an already accepted boundary. */
 if(pm_ready&&pm_committed_step==N_TIME&&
    pm_clock_equal((double)CURRENT_TIME,pm_last_commit,(double)CURRENT_TIMESTEP))return;
 if(!pm_require_cache("end"))pm_die("Missing accepted step cache.");
 if(!pm_gate("end-step cache"))return;
 if(pm_bridge_pending||pm_adjust_step!=N_TIME)
  pm_die("No matching Adjust assembled this interval; check the lee_rfix_update hook.");
 if(!pm_gate("end-step Adjust coverage"))return;
 for(i=0;i<pm_nlc;i++){
  PMCell *p=&pm_cells[pm_lc[i].gi];
  if(p->heat_required&&!p->heat_seen)pm_die("Missing ENERGY source callback on selected fluid/solid adjacent cells; hook *_heat on both mixture and copper zones.");
  if(p->fluid&&(p->macro+p->ml)!=0.0&&!p->transfer_seen)pm_die("Nonzero phase source was not requested on its owner; check mass-transfer hook.");
 }
 if(!pm_gate("accepted source hook coverage"))return;
 if(!pm_collect(Get_Domain(1),0)||!pm_gate("end-step owner exchange"))return;
 stamp=pm_fast_clock();
 pm_check_heat_end();if(!pm_gate("end-step semi-implicit heat convergence"))return;
 if(pm_bridge_locked)pm_check_bridge_phase();
 if(!pm_gate("first-interval phase/film/heat identity"))return;
 /* A frozen first interval cannot retroactively add new-film evaporation.
  * Detect its accepted wet->swept transition now; deposit tags only. */
 if(pm_bridge_locked)pm_deposit_bridge_births();
 if(!pm_gate("first-interval accepted deposition"))return;
 pm_physics_commit();if(!pm_gate("end-step film commit"))return;
 pm_committed_step=N_TIME;pm_bridge_locked=0;
 if(N_TIME==pm_bridge_base_step+1&&pm_bridge_base_step>=0&&pm_rank()==0)
  Message("[PM-RFIX] FIRST_INTERVAL_ACCEPTED step=%lld time=%.17g history_time=%.17g; original per-Adjust physics from the NEXT interval.\n",
   (long long)N_TIME,(double)CURRENT_TIME,pm_faces[0].hist[PF_TIME]);
 pm_perf.commit+=pm_fast_clock()-stamp;
 stamp=pm_fast_clock();pm_publish();pm_perf.publish+=pm_fast_clock()-stamp;
}
#endif

/* Mechanically preserved constitutive and film-history algorithms.
 * Uses exchanged owner data and replica history, never Fluent mesh or PRF.
 * Runtime overrides cell energy with paired (qregular+qfilm) cell heat.
 * History signature 2000+model intentionally REJECTS old serial restart data.
 */
#ifndef PM_PHYSICS_H
#define PM_PHYSICS_H
static double pm_scalar(const PMCell *p,int which)
{return which==0?p->av:(which==1?p->T:(which==2?p->nx:p->ny));}
static int pm_gradient(int i,int which,double *gx,double *gy)
{
 PMCell *p=&pm_cells[i],*v;int j,n,count=0;double dx,dy,d2,w,ds,xx=0,xy=0,yy=0,bx=0,by=0;
 for(n=0;n<p->nn;n++) {
  j=pm_neighbors[p->off+n];v=&pm_cells[j];
  if(which>=2 && (v->ga<1.0 || p->ga<1.0)) continue;
  dx=v->x-p->x;dy=v->y-p->y;d2=dx*dx+dy*dy;if(d2<=1.0e-30) continue;
  w=1.0/d2;ds=pm_scalar(v,which)-pm_scalar(p,which);
  xx+=w*dx*dx;xy+=w*dx*dy;yy+=w*dy*dy;bx+=w*dx*ds;by+=w*dy*ds;count++;
 }
 *gx=*gy=0.0;return count>=2 && pm_solve_gradient(xx,xy,yy,bx,by,gx,gy);
}
static void pm_geometry_fields(double when)
{
 int i,n,j,head=0,tail=0;double ax,ay,bx,by,r=0,h=0,dt;
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];pm_gradient(i,0,&p->gx,&p->gy);pm_gradient(i,1,&p->tx,&p->ty);
  p->ga=sqrt(p->gx*p->gx+p->gy*p->gy);p->nx=p->ga>1.0?p->gx/p->ga:0.0;p->ny=p->ga>1.0?p->gy/p->ga:0.0;
  p->kappa=0.0;p->connected=0;
  if(p->av>PM_ALPHA_MIN && p->x>=PM_PIT_BOTTOM_X && p->x<=PM_PIT_MOUTH_X && p->y<=PM_PIT_RADIUS) {
   p->connected=1;pm_queue[tail++]=i;
  }
 }
 while(head<tail) {
  i=pm_queue[head++];
  for(n=0;n<pm_cells[i].nn;n++) {
   j=pm_neighbors[pm_cells[i].off+n];
   if(!pm_cells[j].connected && pm_cells[j].av>PM_ALPHA_MIN) {pm_cells[j].connected=1;pm_queue[tail++]=j;}
  }
 }
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];
  if(pm_gradient(i,2,&ax,&ay)&&pm_gradient(i,3,&bx,&by)) p->kappa=ax+by;
  if(p->connected&&p->av>=PM_SWEEP_ALPHA_V&&p->x>=PM_PIT_MOUTH_X) {
   r=pm_max(r,p->y);h=pm_max(h,p->x-PM_PIT_MOUTH_X);
  }
 }
 pm_Rb=0.5*(r+h);pm_aspect=r>0.0?h/r:0.0;
 dt=when-pm_faces[0].hist[PF_STATS_TIME];
 pm_RbU=dt>1.0e-15?(pm_Rb-pm_faces[0].hist[PF_RB])/dt:0.0;
 pm_acc=dt>1.0e-15?(pm_RbU-pm_faces[0].hist[PF_RBU])/dt:0.0;
}
static int pm_smooth_wall(const PMFace *w)
{
 int i;double d2,limit=4.0*w->h;
 for(i=0;i<pm_nf;i++) {
  PMFace *v=&pm_faces[i];d2=(v->x-w->x)*(v->x-w->x)+(v->y-w->y)*(v->y-w->y);
  if(d2<limit*limit && w->nx*v->nx+w->ny*v->ny<PM_WALL_NORMAL_COS_MIN) return 0;
 }
 return 1;
}
static void pm_birth_candidate(PMFace *w,double dt,double when)
{
 PMCell *p=&pm_cells[w->ci];double prev,gt,nproj,U,Rm,Ca,delta,theta;
 if(w->born) return;
 w->reject=1;
 if(!PM_FILM_ENABLED||w->base>PM_DRY_DELTA||p->old_volume>0.0||
    w->hist[PF_STATE]!=PS_WET) return;
 prev=w->hist[PF_ALPHA];
 if(prev>=PM_SWEEP_ALPHA_V||p->av<PM_SWEEP_ALPHA_V||p->av-prev<PM_MIN_SWEEP_ALPHA_CHANGE) return;
 if(!p->connected) {w->reject=2;return;}
 nproj=p->gx*w->nx+p->gy*w->ny;
 gt=sqrt(pm_max(0.0,p->ga*p->ga-nproj*nproj));
 if(gt<PM_MIN_TANGENT_GRAD) {w->reject=3;return;}
 U=(p->av-prev)/(dt*gt);Ca=p->mu*U/PM_SIGMA;
 w->speed=U;w->Ca=Ca;
 if(Ca<PM_CA_MIN||Ca>PM_CA_MAX) {w->reject=4;return;}
 if(!pm_smooth_wall(w)) {w->reject=6;return;}
 if(PM_RM_METHOD==1) {
  if(w->x<PM_PIT_MOUTH_X-PM_GEOM_TOL||pm_aspect<PM_HEMISPHERE_ASPECT_MIN||
     pm_aspect>PM_HEMISPHERE_ASPECT_MAX) {w->reject=9;return;}
  Rm=pm_zhang_rm(pm_Rb,pm_RbU,pm_acc,p->rl,PM_SIGMA);
  U=pm_RbU;Ca=p->mu*U/PM_SIGMA;w->speed=U;w->Ca=Ca;
  if(Ca<PM_CA_MIN||Ca>PM_CA_MAX) {w->reject=4;return;}
 } else Rm=fabs(p->kappa)>1.0e-8?1.0/fabs(p->kappa):-1.0;
 w->Rm=Rm;
 if(Rm<PM_MIN_CURVATURE_RADIUS_IN_H*pm_max(w->h,p->h)||Rm>PM_MAX_LOCAL_RM) {w->reject=5;return;}
 delta=pm_ll_delta(Rm,U,p->mu,PM_SIGMA);w->predicted=delta;
 if(delta<=PM_DRY_DELTA||delta>PM_MAX_FILM_CELL_FRACTION*p->V/p->area) {w->reject=7;return;}
 if((1.0-p->av)*p->V<=0.0) {w->reject=8;return;}
 theta=pm_clip((PM_SWEEP_ALPHA_V-prev)/(p->av-prev),0.0,1.0);
 w->active_dt=(1.0-theta)*dt;
 w->birth_time=when-dt+theta*dt;
 w->base=delta;w->born=w->fresh=1;w->reject=0;
}
static void pm_physics_update(Domain *d,double when,int step,double dt)
{
 int i,k,ok,slot;double q,next,ks,Ts,Ri,Kt,kf,scale,cap,duration;
 (void)d;
 if(!Data_Valid_P()) return;
 if(!pm_ready) {pm_die("Run *_start for NEW history or *_resume after reading saved data before iterating.");return;}
 if(!pm_finite(dt)||dt<=0.0) {pm_die("Positive physical transient time step required.");return;}
 /* Reference temperatures belong to the SAME physics publication as q.
  * Do not overwrite them if a repeated Adjust reuses that publication. */
 for(i=0;i<pm_nt;i++)pm_cells[i].energy_Tref=pm_cells[i].T;
 /* owner fields already exchanged by the synchronized wrapper */pm_geometry_fields(when);
 if(pm_cache_step!=step || pm_cache_time!=when) {
  pm_cache_step=step;pm_cache_time=when;pm_cache_dt=dt;
  for(i=0;i<pm_nf;i++) {
   PMFace *w=&pm_faces[i];
   if(w->hist[PF_SIGNATURE]!=PM_HISTORY_SIGNATURE) {pm_die("Missing/wrong model history signature. Start a NEW comparable run, or resume same model.");return;}
   w->base=w->hist[PF_DELTA];w->born=w->fresh=0;w->reject=0;
   w->active_dt=dt;w->birth_time=w->hist[PF_BIRTH];
  }
 } else if(fabs(dt-pm_cache_dt)>1.0e-12*dt) {pm_die("Time step changed during a physical step.");return;}
 /* A provisional nonlinear-iteration overshoot is not a physical sweep.
  * Cancel it before assembling the next shared cache; nothing persistent
  * has been committed yet. A later genuine crossing may be reconsidered. */
 for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];
  if(w->born&&pm_cells[w->ci].av<PM_SWEEP_ALPHA_V) {
   w->base=w->hist[PF_DELTA];w->born=w->fresh=0;w->active_dt=dt;
  }
 }
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];PMInput a;double Te;
  p->old_volume=p->birth_volume=0.0;p->ml=p->mlraw=p->energy=0.0;p->factor=1.0;p->co=0.0;
  for(slot=PC_GAX;slot<=PC_RHOV_SAT;slot++) p->udm[slot]=0.0;
  for(k=p->first;k>=0;k=pm_faces[k].next) p->old_volume+=pm_faces[k].base*pm_faces[k].A;
  memset(&a,0,sizeof(a));a.av=p->av;a.rl=p->rl;a.rv=p->rv;a.T=p->T;a.Ts=p->Ts;a.pv=p->p;
  /* Tanasawa uses SATURATED reference density, not an arbitrary old case's
   * material vapor density. The limiter still uses actual VOF p->rv. */
  if(PM_MODEL_KIND==PM_TANASAWA) a.rv=pm_rhov_sat(p->Ts);
  a.kl=p->kl;a.kv=p->kv;a.gax=p->gx;a.gay=p->gy;a.gTx=p->tx;a.gTy=p->ty;
  a.hfg=PM_HFG;a.Rv=PM_RV;a.ac=PM_ACCOMMODATION;a.fe=PM_LEE_FE;a.fc=PM_LEE_FC;a.cl=PM_IHF_CL;a.cv=PM_IHF_CV;
  p->macro=0.0;
  if(p->av>PM_ALPHA_MIN&&p->av<PM_ALPHA_MAX) {
   /* Shifted deadband changes the constitutive temperature consistently. */
   if(PM_MODEL_KIND!=PM_IHF) {
    Te=pm_deadband(p->T-p->Ts,PM_TEMP_DEADBAND);a.T=p->Ts+Te;
   }
   p->macro=pm_macro_raw(PM_MODEL_KIND,&a,&ok);
   if(!ok) {pm_die("Constitutive law failed for interface input.");return;}
   if(PM_MODEL_KIND==PM_LEE) p->macro*=pm_band_weight(p->av,PM_ALPHA_MIN,PM_ALPHA_MAX);
   if(PM_MODEL_KIND==PM_IHF && PM_IHF_TEMP_GATE && p->macro*(p->T-p->Ts)<=0.0) p->macro=0.0;
  }
  p->udm[PC_MAC_RAW]=p->macro;
 }
 for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  pm_birth_candidate(w,dt,when);
  if(w->fresh) p->birth_volume+=w->base*w->A;
 }
 /* All faces sharing ONE donor cell share ONE birth inventory. Old face
  * inventory is never capped in Adjust (avoids subtracting evaporation twice). */
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];cap=pm_max(0.0,(1.0-p->av)*p->V-p->old_volume);
  scale=p->birth_volume>0.0?pm_min(1.0,cap/p->birth_volume):1.0;
  if(scale<1.0) for(k=p->first;k>=0;k=pm_faces[k].next)
   if(pm_faces[k].fresh) pm_faces[k].base*=scale;
 }
 for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  ks=pm_cells[w->si].kl;Ts=pm_cells[w->si].T;w->fresh=0;
  if(fabs(p->rl-w->hist[PF_RHOL])>1.0e-8*p->rl) {
   pm_die("This inventory adapter requires CONSTANT liquid density; variable-density film mass is not implemented.");return;
  }
  if(!pm_finite(ks)||ks<=0.0||!pm_finite(Ts)) {pm_die("Invalid solid conductivity/temperature.");return;}
  kf=(1.0-p->av)*p->kl+p->av*p->kv;
  w->conductance=1.0/(w->ds/ks+w->df/kf);
  w->regular_fraction=1.0;
  w->qbase=w->conductance*(Ts-p->T);w->qraw=w->q=w->qfilm=0.0;
  w->qregular=w->qbase;w->trial=w->base;w->thermal=0;w->film_duration=0.0;
  if(w->base>PM_DRY_DELTA && p->av>PM_WET_ALPHA_V_MAX && Ts>p->Ts) {
   Kt=pm_tanasawa_coefficient(pm_rhov_sat(p->Ts),PM_HFG,p->Ts,PM_RV,PM_ACCOMMODATION);
   if(Kt<=0.0) {pm_die("Invalid kinetic film resistance.");return;}
   Ri=1.0/(PM_HFG*Kt);
   if(w->active_dt<=0.0) {w->qraw=0.0;continue;}
   ok=pm_film_step(w->base,PM_DRY_DELTA,w->active_dt,Ts-p->Ts,p->kl,w->ds/ks+Ri,p->rl,PM_HFG,&next,&q);
   if(!ok) {pm_die("Film depletion failed.");return;}
   duration=p->rl*PM_HFG/(Ts-p->Ts)*(w->base-PM_DRY_DELTA)*
    ((w->base+PM_DRY_DELTA)/(2.0*p->kl)+w->ds/ks+Ri);
   w->film_duration=pm_min(w->active_dt,duration);
   q*=w->active_dt/dt;
   w->qraw=q;w->thermal=1;p->mlraw+=q*w->A/(PM_HFG*p->V);
  }
 }
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];
  /* Conservative CELLWISE exclusion, not an exact PLIC area partition. */
  if(p->mlraw>0.0) p->macro=0.0;
  if(!pm_limit(p->macro,p->mlraw,p->av,p->rl,p->rv,dt,PM_MAX_MASS_CO,PM_MAX_DONOR_FRACTION,&p->factor,&p->co)) {
   pm_die("Source limiter failed.");return;
  }
  p->macro*=p->factor;p->ml=p->mlraw*p->factor;p->energy=p->ml*PM_HFG;
 }
 for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  ks=pm_cells[w->si].kl;Ts=pm_cells[w->si].T;
  if(w->thermal) {
   w->qfilm=w->qraw*p->factor;
   w->trial=pm_max(PM_DRY_DELTA,w->base-w->qfilm*dt/(p->rl*PM_HFG));
   duration=w->active_dt;
   if(p->factor>=1.0-1.0e-12 && w->trial<=PM_DRY_DELTA*(1.0+1.0e-6)) duration=w->film_duration;
   /* Do NOT compute this fraction by qregular/qbase: qbase can be zero
    * while its thermal derivative is finite and nonzero. */
   w->regular_fraction=1.0-pm_clip(duration/dt,0.0,1.0);
   w->qregular=w->regular_fraction*w->qbase;
   w->q=w->qfilm+w->qregular;
  } else {w->q=w->qbase;w->qregular=w->qbase;}
  w->Tw=Ts-w->q*w->ds/ks;
  if(w->base>PM_DRY_DELTA) {
   p->udm[PC_AOV]+=w->A/p->V;
   p->udm[PC_DELTA]+=w->base*w->A/p->area;
   p->udm[PC_TRIAL]+=w->trial*w->A/p->area;
  }
  p->udm[PC_TW]+=w->Tw*w->A/p->area;
  p->udm[PC_BIRTHS]+=w->born;
 }
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];
  p->udm[PC_GAX]=p->gx;p->udm[PC_GAY]=p->gy;
  p->udm[PC_GTX]=p->tx;p->udm[PC_GTY]=p->ty;p->udm[PC_GA]=p->ga;
  p->udm[PC_MAC]=p->macro;p->udm[PC_ML_RAW]=p->mlraw;
  p->udm[PC_ML]=p->ml;p->udm[PC_TOTAL]=p->macro+p->ml;
  p->udm[PC_LIMIT]=p->factor;p->udm[PC_CO]=p->co;
  p->udm[PC_QML]=p->energy;p->udm[PC_CONNECTED]=p->connected;
  p->udm[PC_TIME]=when;p->udm[PC_PABS]=p->p;
  p->udm[PC_TSAT]=p->Ts;p->udm[PC_KAPPA]=p->kappa;
  p->udm[PC_RHOV_SAT]=pm_rhov_sat(p->Ts);
  p->udm[PC_STATUS]=(p->mlraw>0.0?2.0:1.0)+(p->factor<0.999999?10.0:0.0);
 }
 pm_cache_valid=1;pm_cache_iter=N_ITER;
}
static void pm_physics_start(Domain *d,int resume)
{
 int i,s;double a,tmin=DBL_MAX,tmax=-DBL_MAX;
 (void)d;
 for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];a=pm_cells[w->ci].av;
  if(!resume) {
   for(s=20;s<PM_UDM_COUNT;s++) w->hist[s]=0.0;
   w->hist[PF_ALPHA]=a;
   w->hist[PF_STATE]=a<=PM_WET_ALPHA_V_MAX?PS_WET:PS_UNSEEN;
   w->hist[PF_WET_COUNT]=a<=PM_WET_ALPHA_V_MAX?PM_REWET_STEPS:0;
   w->hist[PF_TIME]=CURRENT_TIME;
   w->hist[PF_STATS_TIME]=CURRENT_TIME;
   w->hist[PF_SIGNATURE]=PM_HISTORY_SIGNATURE;
   w->hist[PF_RHOL]=pm_cells[w->ci].rl;
  }
  if(w->hist[PF_SIGNATURE]!=PM_HISTORY_SIGNATURE) {pm_die("Resume history signature missing/wrong model; never silently initialize.");return;}
  for(s=20;s<=PF_RHOL;s++) if(!pm_finite(w->hist[s])) {
   pm_die("Nonfinite persistent face history.");return;
  }
  if(!pm_finite(w->hist[PF_DELTA])||w->hist[PF_DELTA]<0.0||
     !pm_finite(w->hist[PF_ALPHA])||w->hist[PF_ALPHA]<0.0||w->hist[PF_ALPHA]>1.0||
     !pm_finite(w->hist[PF_TIME])||!pm_finite(w->hist[PF_RHOL])||w->hist[PF_RHOL]<=0.0||
     w->hist[PF_STATE]<PS_UNSEEN||w->hist[PF_STATE]>PS_DRY||
     w->hist[PF_STATE]!=(int)w->hist[PF_STATE]||
     w->hist[PF_EVAP]<0.0||w->hist[PF_LOSS]<0.0||
     w->hist[PF_RETURN]<0.0||w->hist[PF_DEPOSITED]<0.0) {
   pm_die("Corrupt/incompatible face history; do not resume this data.");return;
  }
  a=w->hist[PF_TIME];tmin=pm_min(tmin,a);tmax=pm_max(tmax,a);
 }
 if(tmax-tmin>1.0e-12||fabs(CURRENT_TIME-tmax)>1.0e-12) {pm_die("Face history time must equal the loaded flow time; stale/future history cannot be resumed.");return;}
 pm_last_commit=tmax;pm_geometry_fields((double)CURRENT_TIME);
 if(!resume) for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];w->hist[PF_RB]=pm_Rb;w->hist[PF_RBU]=0.0;
 }
 pm_cache_step=-1;pm_physics_update(d,(double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP);
 if(pm_rank()==0) Message("[PM-P] model=%d FIXED Tsat=%.14g K, signature=%d; %s; cells=%d, physical wall faces=%d, time=%.12g. PARALLEL reference.\n",
  PM_MODEL_KIND,(double)PM_TSAT_FIXED_K,(int)PM_HISTORY_SIGNATURE,resume?"RESUMED":"NEW HISTORY",pm_nc,pm_nf,(double)CURRENT_TIME);
}
/* Synchronized preparation only. Both initial and resumed histories have
 * just been verified at the accepted boundary. Predictor writes TRIAL RAM
 * and cell diagnostics, never PF_TIME/PF_DELTA/ledgers. */
static void pm_prepare_resume_bridge(Domain *d)
{
 int i;double base=(double)CURRENT_TIME,dt=(double)CURRENT_TIMESTEP,target=base+dt;
 if(N_TIME==INT_MAX||!pm_finite(dt)||dt<=0.0||!pm_finite(target)||target<=base){
  pm_die("Cannot prepare a representable positive next transient interval.");return;
 }
 pm_bridge_base_step=N_TIME;pm_bridge_base_time=base;
 pm_bridge_pending=1;pm_bridge_used=pm_bridge_locked=0;
 pm_adjust_step=-1;pm_committed_step=N_TIME;
 pm_cache_valid=0;pm_cache_step=-1;
 pm_physics_update(d,target,N_TIME+1,dt);
 pm_seen_step=N_TIME+1;pm_seen_time=target;
 for(i=0;i<pm_nt;i++)pm_cells[i].heat_seen=pm_cells[i].transfer_seen=0;
}
static void pm_refresh_bridge_heat(void)
{
 int i;double ks,Ts,kf;
 if(!pm_clock_equal((double)CURRENT_TIME,pm_cache_time,pm_cache_dt)||
    N_TIME!=pm_cache_step||fabs((double)CURRENT_TIMESTEP-pm_cache_dt)>1.0e-12*pm_cache_dt){
  pm_die("Frozen restart predictor cannot cross a physical interval or dt change.");return;
 }
 for(i=0;i<pm_nt;i++)pm_cells[i].energy_Tref=pm_cells[i].T;
 pm_geometry_fields((double)CURRENT_TIME);
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  ks=pm_cells[w->si].kl;Ts=pm_cells[w->si].T;
  if(fabs(p->rl-w->hist[PF_RHOL])>1.0e-8*p->rl||
     !pm_finite(ks)||ks<=0.0||!pm_finite(Ts)){
   pm_die("Invalid conductivity/temperature or nonconstant density in restart interval.");return;
  }
  kf=(1.0-p->av)*p->kl+p->av*p->kv;
  if(!pm_finite(kf)||kf<=0.0){pm_die("Invalid fluid conductivity in restart heat refresh.");return;}
  w->conductance=1.0/(w->ds/ks+w->df/kf);
  w->qbase=w->conductance*(Ts-p->T);
  w->qregular=w->regular_fraction*w->qbase;
  w->q=w->qfilm+w->qregular;w->Tw=Ts-w->q*w->ds/ks;
 }
 pm_cache_iter=N_ITER; /* diagnostic only; mass/film snapshot unchanged */
}
/* ONLY the consumed first predictor interval uses this endpoint birth
 * staging. Original LL/Ca/geometry/availability tests are reused unchanged.
 * No mass source or heat is added after the equations have been solved. */
static void pm_deposit_bridge_births(void)
{
 int i,k,births=0;double cap,scale;
 pm_geometry_fields((double)CURRENT_TIME);
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];p->birth_volume=p->old_volume=0.0;
  for(k=p->first;k>=0;k=pm_faces[k].next)p->old_volume+=pm_faces[k].base*pm_faces[k].A;
 }
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];
  pm_birth_candidate(w,pm_cache_dt,(double)CURRENT_TIME);
  if(w->fresh)pm_cells[w->ci].birth_volume+=w->base*w->A;
 }
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];cap=pm_max(0.0,(1.0-p->av)*p->V-p->old_volume);
  scale=p->birth_volume>0.0?pm_min(1.0,cap/p->birth_volume):1.0;
  for(k=p->first;k>=0;k=pm_faces[k].next){
   PMFace *w=&pm_faces[k];
   if(w->fresh){
    w->base*=scale;w->trial=w->base;w->fresh=0;births++;
    /* qfilm/qraw remain zero: this tag did not evaporate in this interval. */
   }
  }
 }
 if(pm_rank()==0&&births)Message("[PM-RFIX] first frozen interval: %d newly swept faces tagged at accepted end; evaporation begins NEXT interval. No retroactive phase/heat source.\n",births);
}
/* Check the consumed predictor, BEFORE any accepted-state tag-only birth
 * or transport reconciliation changes its inventory representation. */
static void pm_check_bridge_phase(void)
{
 int i;double mass=0.0,film=0.0,power=0.0,tol;
 for(i=0;i<pm_nc;i++)mass+=pm_cells[i].ml*pm_cells[i].V*pm_cache_dt;
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  if(fabs(p->rl-w->hist[PF_RHOL])>1.0e-8*p->rl){
   pm_die("Liquid density changed at accepted restart endpoint; film mass is not defined for variable density.");return;
  }
  film+=pm_max(0.0,w->base-w->trial)*p->rl*w->A;
  power+=w->qfilm*w->A;
 }
 tol=1.0e-30+1.0e-8*pm_max(fabs(mass),fabs(film));
 if(!pm_finite(mass)||!pm_finite(film)||fabs(mass-film)>tol||
    !pm_finite(power)||fabs(mass-power*pm_cache_dt/PM_HFG)>tol)
  pm_die("First-interval mass / film depletion / latent-heat identity failed; history NOT committed.");
}
static void pm_report(void)
{
 if(pm_rank()!=0)return;
 int i,active=0,born=0,reject[10]={0};double mac=0,ml=0,M=0,E=0,L=0,R=0,Q=0,D=0;
 if(!pm_ready) {Message("[PM] Not started.\n");return;}
 for(i=0;i<pm_nc;i++) {mac+=pm_cells[i].macro*pm_cells[i].V;ml+=pm_cells[i].ml*pm_cells[i].V;}
 for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];double dd=w->hist[PF_DELTA];
  M+=p->rl*dd*w->A;E+=w->hist[PF_EVAP];L+=w->hist[PF_LOSS];R+=w->hist[PF_RETURN];
  D+=w->hist[PF_DEPOSITED];
  if(dd>PM_DRY_DELTA) active++;if(w->born) born++;if(w->thermal) Q+=w->qfilm*w->A;
  if(w->reject>=0&&w->reject<10) reject[w->reject]++;
 }
 Message("[PM] t=%.12g macro=%.9g kg/s ml=%.9g kg/s Qml=%.9g W taggedM=%.9g kg evapCum=%.9g kg transportUntag=%.9g kg rewetUntag=%.9g kg active=%d new=%d\n",
  (double)CURRENT_TIME,mac*PM_AXISYM_FACTOR,ml*PM_AXISYM_FACTOR,Q*PM_AXISYM_FACTOR,M*PM_AXISYM_FACTOR,
  E*PM_AXISYM_FACTOR,L*PM_AXISYM_FACTOR,R*PM_AXISYM_FACTOR,active,born);
 Message("[PM] rejection codes 1..9: %d %d %d %d %d %d %d %d %d; see README.\n",
  reject[1],reject[2],reject[3],reject[4],reject[5],reject[6],reject[7],reject[8],reject[9]);
 Message("[PM] tag-ledger deposited-minus-evap-loss-return-remaining = %.9g kg; lost/deposited=%.6g\n",
  (D-E-L-R-M)*PM_AXISYM_FACTOR,D>0.0?L/D:0.0);
 Message("[PM-P HEAT-R2] last accepted-state coupling: net=%.9g W throughput=%.9g W max|Tfinal-Tref|=%.9g K; UDM46=reference,47=K,48=Tref,49=end-state source,50=dT.\n",
  pm_heat_net_W,pm_heat_throughput_W,pm_heat_max_dT);
 if(D>0.0&&L/D>0.10) Message("[PM] WARNING: >10%% tagged film was untagged by VOF transport/inventory reconciliation. A persistent film prediction is NOT resolved; refine or use a validated retention/film-VOF solver.\n");
}
static void pm_physics_commit(void)
{
 int i,k,wet,prior_state;double dt,cap,vol,scale,dnew,old,consumed;
 if(!Data_Valid_P()) return;/* checked collectively by the wrapper */
 if(CURRENT_TIME<=pm_last_commit+1.0e-15) return;
 dt=pm_cache_dt;
 if(fabs((CURRENT_TIME-pm_last_commit)-dt)>1.0e-6*dt) {
  pm_die("History was not committed every physical time step; do not infer missing film history.");return;
 }
 /* Read converged donor alpha ONLY for final inventory reconciliation. */
 /* owner fields already exchanged by the synchronized wrapper */
 for(i=0;i<pm_nf;i++) if(pm_faces[i].born && pm_cells[pm_faces[i].ci].av<PM_SWEEP_ALPHA_V) {
  pm_die("Provisional birth is unsupported by final alpha: reduce dt / converge inner iterations before committing history.");return;
 }
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];vol=0.0;
  for(k=p->first;k>=0;k=pm_faces[k].next) vol+=pm_faces[k].trial*pm_faces[k].A;
  cap=(1.0-p->av)*p->V;scale=vol>0.0?pm_min(1.0,cap/vol):1.0;
  for(k=p->first;k>=0;k=pm_faces[k].next) {
   PMFace *w=&pm_faces[k];old=w->base;dnew=w->trial*scale;
   prior_state=(int)w->hist[PF_STATE];
   consumed=pm_max(0.0,old-w->trial)*p->rl*w->A;
   w->hist[PF_EVAP]+=consumed;
   w->hist[PF_LOSS]+=pm_max(0.0,w->trial-dnew)*p->rl*w->A;
   wet=p->av<=PM_WET_ALPHA_V_MAX;
   if(wet) {
    w->hist[PF_RETURN]+=dnew*p->rl*w->A;dnew=0.0;
    w->hist[PF_WET_COUNT]=pm_min(PM_REWET_STEPS,w->hist[PF_WET_COUNT]+1.0);
   } else w->hist[PF_WET_COUNT]=0.0;
   if(w->born) {
    w->hist[PF_BIRTH]=w->birth_time;
    w->hist[PF_DELTA0]=old;w->hist[PF_GENERATION]+=1.0;
    w->hist[PF_DEPOSITED]+=old*p->rl*w->A;
   }
   w->hist[PF_DELTA]=dnew;
   w->hist[PF_ALPHA]=p->av;w->hist[PF_TIME]=CURRENT_TIME;
   w->hist[PF_STATE]=dnew>PM_DRY_DELTA?PS_FILM:
    ((wet&&w->hist[PF_WET_COUNT]>=PM_REWET_STEPS)||
     (prior_state==PS_WET && old<=0.0 && p->av<PM_SWEEP_ALPHA_V)?PS_WET:(old>0.0?PS_DRY:PS_UNSEEN));
   w->hist[PF_RB]=pm_Rb;w->hist[PF_RBU]=pm_RbU;
   w->hist[PF_STATS_TIME]=CURRENT_TIME;
   w->hist[PF_Q]=w->qfilm;w->hist[PF_TW]=w->Tw;
   w->hist[PF_SPEED]=w->speed;w->hist[PF_RM]=w->Rm;
   w->hist[PF_CA]=w->Ca;w->hist[PF_REJECT]=w->reject;
  }
 }
 pm_last_commit=CURRENT_TIME;
 if(PM_REPORT_EVERY>0 && N_TIME%PM_REPORT_EVERY==0) pm_report();
}
#endif

#endif
#endif

DEFINE_ADJUST(lee_rfix_update,domain)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_update(domain);
#endif
}
DEFINE_LINEARIZED_MASS_TRANSFER(lee_rfix_transfer,c,t,fi,fsi,ti,tsi,lf,lt)
{
 (void)fsi;(void)tsi;
#if !RP_HOST
 return pm_transfer(c,t,fi,ti,lf,lt);
#else
 if(lf)*lf=0.0;if(lt)*lt=0.0;return 0.0;
#endif
}
DEFINE_SOURCE(lee_rfix_heat,c,t,dS,eqn)
{
 dS[eqn]=0.0;
#if !RP_HOST
 return pm_energy(c,t,&dS[eqn]);
#else
 return 0.0;
#endif
}
DEFINE_PROFILE(lee_rfix_fluid_wall,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,0);
#endif
}
DEFINE_PROFILE(lee_rfix_solid_wall,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,1);
#endif
}
DEFINE_EXECUTE_AT_END(lee_rfix_commit)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_commit();
#endif
}
DEFINE_ON_DEMAND(lee_rfix_start)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_start(Get_Domain(1),0);
#endif
}
DEFINE_ON_DEMAND(lee_rfix_resume)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_start(Get_Domain(1),1);
#endif
}
DEFINE_ON_DEMAND(lee_rfix_report)
{
#if !RP_HOST
 if(!pm_gate("report callback status"))return;
 pm_report();
#endif
}

/* Run while paused BETWEEN accepted time steps, after matching preparation.
 * Verification is collective; source callbacks NEVER call these routines. */

DEFINE_ON_DEMAND(lee_rfix_fast_profile)
{
#if !RP_HOST
 if(!pm_gate("FAST profile status"))return;
 pm_fast_profile_print();
#endif
}
DEFINE_ON_DEMAND(lee_rfix_fast_profile_reset)
{
#if !RP_HOST
 if(!pm_gate("FAST profile reset status"))return;
 pm_fast_profile_clear();
#endif
}
DEFINE_ON_DEMAND(lee_rfix_fast_verify)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_fast_verify(Get_Domain(1));
#endif
}

/* These automatic read hooks invalidate RAM only, including when the same
 * library stays loaded during rollback. Do not hook them in Adjust/End. */
DEFINE_EXECUTE_AFTER_CASE(lee_rfix_after_case,libname)
{
 (void)libname;
#if !RP_HOST
 pm_invalidate_runtime();
#endif
}
DEFINE_EXECUTE_AFTER_DATA(lee_rfix_after_data,libname)
{
 (void)libname;
#if !RP_HOST
 pm_invalidate_runtime();
#endif
#if RP_HOST || !RP_NODE
 Message("[PM-RFIX] data read: RAM cache invalidated; preserve UDM history, then execute lee_rfix_resume after setting dt.\n");
#endif
}

