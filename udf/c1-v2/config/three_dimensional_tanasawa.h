/* ACTUAL Fluent standalone UDF. Existing interface-local macro +
 * swept-film/depletion baseline; NOT a new wall-transport solver.
 * Changes: explicit SAME interface gate, gross/segment diagnostics. */
/* BOILING-ML FINAL,2026-10-21: tanasawa, three_dimensional.
 * Compile ONLY thisC; geometry math/runtime is embedded below.
 * 64 GLOBAL UDM; fixed conformal mesh,water/vapor,two phases,double.
 * Frozen FINAL new-history mainline. Never resume old R2/R3/R4 data here.
 * For old signature3001 axisymmetric Lee, see compatibility/ instead.
 * NO dynamic contact-angle model; zero-heat hooks are heat flux only.
 * See ../README.md BEFORE running. Offline checks != Fluent/MPI validation. */
#define PM_RELEASE_BUILD "FLUENT_INTERFACE_ML_20261027_C1"
#define PM_GEOMETRY 3
#define PM_MODEL_KIND 3
/* No 3D case/zone IDs were provided. These are intentionally INVALID.
 * Enter ALL actual3D fluid-facing walls,solid-facing shadows,pit zones.
 * Then set PM_CONFIG_CONFIRMED=1. Do not copy screenshot2D IDs blindly.
 * The SAME3D code handles single/multiple pits and coalescence. */
#define PM_CONFIG_CONFIRMED 0
#define PM_WALL_COUNT 1
static const int pm_wall_ids[PM_WALL_COUNT]={-1};
static const int pm_shadow_ids[PM_WALL_COUNT]={-2};
#define PM_PIT_COUNT 1
static const int pm_pit_zone_ids[PM_PIT_COUNT]={-3};

/* Change model parameters HERE, then rebuild both host/node libraries.
 * Lee defaults PRESERVE the supplied R3 source: fe=fc=100 s^-1, not10. */
#define PM_LIQUID_INDEX 0
#define PM_VAPOR_INDEX 1
#define PM_UDM_COUNT 64
#ifndef PM_TSAT_MODE
#define PM_TSAT_MODE 1
#endif
#ifndef PM_TSAT_CONST
#define PM_TSAT_CONST 373.12429580541163
#endif
/* 1=fixed Tsat (physical approximation);0=original pressure-law Tsat.
 * In both modes fluid absolute pressure must be finite and positive. */
#define PM_HISTORY_SIGNATURE (5000.0+100.0*PM_GEOMETRY+10.0*PM_MODEL_KIND+PM_TSAT_MODE)
#define PM_LEE_FE 100.0
#define PM_LEE_FC 100.0
#define PM_ACCOMMODATION 0.0345
#define PM_HFG 2.2564e6
#define PM_RV 461.5228083
#define PM_SIGMA 0.05891
#define PM_IHF_CL 1.0
#define PM_IHF_CV 1.0
#define PM_IHF_TEMP_GATE 0
#define PM_ALPHA_MIN 0.01
#define PM_ALPHA_MAX 0.99
#define PM_INTERFACE_GRAD_MIN 1.0
#define PM_TEMP_DEADBAND 0.05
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
#define PM_MIN_CURVATURE_RADIUS_IN_H 2.0
#define PM_MAX_LOCAL_RM 0.005
#define PM_MIN_NORMAL_DISTANCE_RATIO 0.50
#define PM_FILM_ENABLED 1
#define PM_REPORT_EVERY 100
#define PM_HEAT_BALANCE_REL_TOL 1.0e-3
/* W for axi/full ring and3D; W/m for planar. */
#define PM_HEAT_BALANCE_ABS_TOL 1.0e-8
#define PM_GEOM_TOL 1.0e-10
#define PM_MAX_CELLS 200000
#define PM_MAX_WALL_FACES 20000
#define PM_MAX_NEIGHBORS 64
/* Diagnostic T gradient may be skipped for non-IHF models. IHF always
 * computes the physical T gradient, even if this diagnostic switch is0. */
#ifndef PM_DIAGNOSTIC_T_GRAD
#define PM_DIAGNOSTIC_T_GRAD 1
#endif
#ifndef PM_FAST_FIELDS
#define PM_FAST_FIELDS 1
#endif
#ifndef PM_FAST_TREE_BCAST
#define PM_FAST_TREE_BCAST 1
#endif
#ifndef PM_FAST_AUDIT_EVERY_STEPS
#define PM_FAST_AUDIT_EVERY_STEPS 100
#endif

