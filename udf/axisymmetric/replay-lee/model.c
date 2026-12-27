/* Adaptive Lee (host hooks retain preheat CFF ABI names) with source-only Landau-Levich film.
 * 72 GLOBAL UDMs. Initialize a new seed with the matching start hook.
 * For a mesh switch, resume only a saved accepted step of this model. */
#define PM_RELEASE_BUILD "LEE_SEED_SURFACE_IG_B24_20261218_DUAL_PROBE"
#define PM_GEOMETRY 1
/* PM_LEE_MODE: 1 adaptive evaporation, 2 fixed control, 0 local Tanasawa reference.
 * PM_FIXTURE permits separate local comparative tests only, never production. */
#ifndef PM_LEE_MODE
#define PM_LEE_MODE 1
#endif
#ifndef PM_FIXTURE
#define PM_FIXTURE 0
#endif
#if PM_LEE_MODE && !PM_FIXTURE
#define PM_MODEL_KIND 1
#else
#define PM_MODEL_KIND 3
#endif
#define PM_CONFIG_CONFIRMED 1
#define PM_WALL_COUNT 2
static const int pm_wall_ids[PM_WALL_COUNT]={40,37};
static const int pm_shadow_ids[PM_WALL_COUNT]={4,5};
#define PM_PIT_COUNT 1
static const int pm_pit_zone_ids[PM_PIT_COUNT]={84};
/* Screenshot: fluid84+138, copper111; heater44 remains external heat BC.
 * Wall40/37 MUST adjoin fluid, shadow4/5 MUST adjoin copper.
 * Axisymmetric: x axial, y radial>=0; full-ring diagnostic factor2*pi. */

/* Change model parameters HERE, then rebuild both host/node libraries.
 * PM_LEE_FE is used only by fixed controls. The default uses Chen evaporation.
 * Lee defaults PRESERVE the supplied R3 source: fe=fc=100 s^-1, not10. */
#define PM_LIQUID_INDEX 0
#define PM_VAPOR_INDEX 1
#define PM_UDM_COUNT 72
#ifndef PM_MACRO_CLOSURE
#define PM_MACRO_CLOSURE 2 /* 0 mechanics control, 1 Stefan, 2 Tanasawa/heat */
#endif
#ifndef PM_MACRO_TSAT_PRESSURE
#define PM_MACRO_TSAT_PRESSURE 0 /* 1 pure-vapour side absolute pressure */
#endif
#define PM_IH_OUTLET 42
#define PM_IH_CUT_MIN 1.0e-6
#define PM_IH_PROBE_PURE 0.01
#define PM_IH_VAPOR_REACH_M 45.0e-6
#define PM_IH_VAPOR_BOX_M 88.0e-6
#define PM_IH_VAPOR_HOPS 32
#define PM_IH_DONOR_FRACTION 1.0
#if PM_MACRO_CLOSURE < 0 || PM_MACRO_CLOSURE > 2 || (PM_MACRO_TSAT_PRESSURE != 0 && PM_MACRO_TSAT_PRESSURE != 1)
#error "Invalid interface heat closure options."
#endif
#ifndef PM_TSAT_MODE
#define PM_TSAT_MODE 1
#endif
#ifndef PM_TSAT_CONST
#define PM_TSAT_CONST 373.12429580541163
#endif
/* 1=fixed Tsat (physical approximation);0=original pressure-law Tsat.
 * In both modes fluid absolute pressure must be finite and positive. */
#if PM_LEE_MODE && !PM_FIXTURE
#define PM_HISTORY_SIGNATURE (27121+10*PM_LEE_MODE)
#else
#define PM_HISTORY_SIGNATURE (23000+100.0*PM_GEOMETRY+10.0*PM_MACRO_CLOSURE+PM_FILM_ENABLED)
#endif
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
/* Legacy startup-report metadata. The new thermal closure is passed to
 * Fluent at full value and never clocks an artificial ramp. */
#ifndef PM_STARTUP_RAMP_S
#define PM_STARTUP_RAMP_S 0.0
#endif
/* Fluent N_TIME is written exactly into a double-precision wall UDM. */
#define PM_MAX_EXACT_SAVED_STEP 9007199254740991LL
#define PM_MAX_MASS_CO 1.0
#define PM_MAX_DONOR_FRACTION 0.10 /* Legacy fingerprint only. The live macro donor fraction is PM_IH_DONOR_FRACTION (1.0). */
#define PM_WET_ALPHA_V_MAX 0.10
#define PM_SWEEP_ALPHA_V 0.50
#define PM_REWET_STEPS 2
#define PM_MIN_SWEEP_ALPHA_CHANGE 1.0e-4
#define PM_MIN_TANGENT_GRAD 1.0
#define PM_CA_MIN 1.0e-8
#define PM_CA_MAX 0.01
#define PM_DRY_DELTA 1.0e-9
#define PM_WALL_NORMAL_COS_MIN 0.98
#define PM_MIN_CURVATURE_RADIUS_IN_H 2.0
#define PM_MAX_LOCAL_RM 0.005
#define PM_MIN_NORMAL_DISTANCE_RATIO 0.50
#ifndef PM_FILM_ENABLED
#define PM_FILM_ENABLED 1
#endif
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
#define PM_DIAGNOSTIC_T_GRAD 0
#endif
#ifndef PM_CACHE_PROPERTIES
#define PM_CACHE_PROPERTIES 1
#endif
#ifndef PM_CACHE_GEOMETRY
#define PM_CACHE_GEOMETRY 1
#endif
/* Reuse alpha-derived geometry only when every post-clip alpha is bit-identical.
 * This RAM-only switch is intentionally outside the physical history fingerprint. */
#ifndef PM_CACHE_ALPHA_GEOMETRY
#define PM_CACHE_ALPHA_GEOMETRY 1
#endif
#if PM_CACHE_ALPHA_GEOMETRY != 0 && PM_CACHE_ALPHA_GEOMETRY != 1
#error "PM_CACHE_ALPHA_GEOMETRY must be 0 or 1."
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
/* CACHE-20261024 engine, based on frozen FINAL; same-history mainline.
 * Startup uses a bounded, consistent first-interval predictor, no history
 * rewinding. Old signature3001 must use the separate compatibility copy.
 * Canonical FINAL engine. Do not compile directly; use generated standaloneC.
 * Geometry1 axisymmetric,2 planar unit depth,3 true xyz.
 * Never validated in Fluent/MPI here. See README and validation report. */
#ifndef PM_FLUENT_H
#define PM_FLUENT_H
#include "udf.h"
#include <time.h>
#if defined(_WIN32)
/* Win64 ABI: BOOL WINAPI QPC(LARGE_INTEGER*); avoid unavailable SDK headers. */
extern __declspec(dllimport) int __stdcall QueryPerformanceCounter(long long *);
extern __declspec(dllimport) int __stdcall QueryPerformanceFrequency(long long *);
#endif
#if !RP_HOST
static int asc_integrated_auto_running=0;
static void asc_after_commit(void);
static void asc_after_read_reset(void);
static void asc_auto_status_line(void);
static int pm_rank(void);
/* Per-rank monotonic elapsed time. On-demand reports synchronize ranks. */
static double pmw_now(void) {
#if defined(_WIN32)
 static long long frequency=0;
 long long counter;
 if(frequency<=0&&!QueryPerformanceFrequency(&frequency))return -1.0;
 if(frequency<=0||!QueryPerformanceCounter(&counter))return -1.0;
 return (double)counter/(double)frequency;
#else
 struct timespec now;
 if(clock_gettime(CLOCK_MONOTONIC,&now))return -1.0;
 return (double)now.tv_sec+1.0e-9*(double)now.tv_nsec;
#endif
}
static double pmw_adjust_s=0.0,pmw_commit_s=0.0,pmw_cleanup_s=0.0;
static double pmw_cleanup_nested_s=0.0;
static long long pmw_adjust_n=0,pmw_commit_n=0,pmw_last_report_step=-1;
static void pmw_add(double *acc,double begin) {double end=pmw_now(); if(begin>=0.0&&end>=begin)*acc+=end-begin;}
static void pmw_report(void) {
 if(pm_rank()==0) Message("[PM-WALL] rank0 QPC seconds (local, not solver elapsed): Adjust=%.6g calls=%lld Commit=%.6g calls=%lld cleanup=%.6g (included in Commit); t=%.12g step=%lld. Other-rank imbalance not measured.\n",pmw_adjust_s,pmw_adjust_n,pmw_commit_s,pmw_commit_n,pmw_cleanup_s,(double)CURRENT_TIME,(long long)N_TIME);
}
#endif

#include "sg.h"
#include "sg_mphase.h"
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>
#include <time.h>
#include <stdio.h>
/* Fluent Win64 counters are LONG64; only RAM counter stamps are widened.
 * MPI lengths, mesh indices and zone/rank identifiers remain int. */
typedef long long PMCounter;
#ifndef PM_CACHE_PROPERTIES
#define PM_CACHE_PROPERTIES 1
#endif
#ifndef PM_CACHE_GEOMETRY
#define PM_CACHE_GEOMETRY 1
#endif
#if (PM_CACHE_PROPERTIES != 0 && PM_CACHE_PROPERTIES != 1) || (PM_CACHE_GEOMETRY != 0 && PM_CACHE_GEOMETRY != 1)
#error "PM cache switches must be 0 or 1."
#endif
/* Geometry math is embedded here by the standalone source generator. */
#ifndef PM_GEOMETRY_MATH_H
#define PM_GEOMETRY_MATH_H

/* Pure geometry/algebra helpers: no Fluent, MPI, allocation or state access.
 * Every vector/matrix has three storage components; dim is 2 or 3.
 * Numerical dimensions use double, matching the required double-precision
 * Fluent builds.  Never substitute these face checks for C_VOLUME/F_AREA.
 */
#include <float.h>
#include <math.h>
#include <stddef.h>

typedef struct {
    int dim, count, rejected;
    double a[3][3], b[3];
} PMGeoWLS;

enum { PM_GEO_OK = 1, PM_GEO_INVALID = 0, PM_GEO_SINGULAR = -1 };

static int pm_geo_finite(double x)
{ return x == x && x <= DBL_MAX && x >= -DBL_MAX; }

static double pm_geo_dot3(const double a[3], const double b[3])
{ return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }

static void pm_geo_cross3(const double a[3], const double b[3], double c[3])
{
    c[0]=a[1]*b[2]-a[2]*b[1];
    c[1]=a[2]*b[0]-a[0]*b[2];
    c[2]=a[0]*b[1]-a[1]*b[0];
}

/* SPD solve with a dimensionless spectral condition check.  A determinant
 * threshold alone is NOT scale invariant and cannot detect a narrow stencil.
 * Symmetry is checked, not silently assumed.  rcond = lambda_min/lambda_max
 * of max-diagonal-normalized A; output x is zero on every failure.
 */
static int pm_geo_solve_sym(int dim, const double a[3][3],
                            const double b[3], double x[3],
                            double rcond_min, double *rcond)
{
    double m[3][3]={{0}}, e[3][3]={{0}}, l[3][3]={{0}};
    double rhs[3]={0}, y[3]={0}, scale=0.0, lo, hi;
    int i,j,k,sweep;
    for(i=0;i<3;++i) x[i]=0.0;
    if(rcond) *rcond=0.0;
    if((dim!=2 && dim!=3) || !pm_geo_finite(rcond_min) ||
       rcond_min<0.0 || rcond_min>=1.0) return PM_GEO_INVALID;
    for(i=0;i<dim;++i) {
        if(!pm_geo_finite(b[i])) return PM_GEO_INVALID;
        for(j=0;j<dim;++j)
            if(!pm_geo_finite(a[i][j])) return PM_GEO_INVALID;
        if(a[i][i]>scale) scale=a[i][i];
    }
    if(!(scale>DBL_MIN) || !pm_geo_finite(scale)) return PM_GEO_SINGULAR;
    for(i=0;i<dim;++i) {
        rhs[i]=b[i]/scale;
        if(!pm_geo_finite(rhs[i])) return PM_GEO_INVALID;
        for(j=0;j<dim;++j) {
            double z=a[i][j]/scale, zt=a[j][i]/scale;
            if(fabs(z-zt)>128.0*DBL_EPSILON*(1.0+fabs(z)+fabs(zt)))
                return PM_GEO_INVALID;
            m[i][j]=e[i][j]=0.5*(z+zt);
        }
    }
    /* Jacobi rotations: fixed tiny matrices, no generic eigensolver needed. */
    for(sweep=0;sweep<32;++sweep) {
        int p=0,q=1;
        double off=fabs(e[0][1]), diag=0.0;
        for(i=0;i<dim;++i) {
            if(fabs(e[i][i])>diag) diag=fabs(e[i][i]);
            for(j=i+1;j<dim;++j)
                if(fabs(e[i][j])>off) { off=fabs(e[i][j]);p=i;q=j; }
        }
        if(off<=8.0*DBL_EPSILON*(1.0+diag)) break;
        {
            double tau=(e[q][q]-e[p][p])/(2.0*e[p][q]);
            double t=(tau>=0.0?1.0:-1.0)/(fabs(tau)+sqrt(1.0+tau*tau));
            double c=1.0/sqrt(1.0+t*t), s=t*c, epq=e[p][q];
            e[p][p]-=t*epq; e[q][q]+=t*epq;
            e[p][q]=e[q][p]=0.0;
            for(k=0;k<dim;++k) if(k!=p && k!=q) {
                double ekp=e[k][p], ekq=e[k][q];
                e[k][p]=e[p][k]=c*ekp-s*ekq;
                e[k][q]=e[q][k]=s*ekp+c*ekq;
            }
        }
    }
    lo=hi=e[0][0];
    for(i=1;i<dim;++i) {
        if(e[i][i]<lo) lo=e[i][i];
        if(e[i][i]>hi) hi=e[i][i];
    }
    if(!(lo>0.0) || !(hi>0.0) || !pm_geo_finite(lo/hi))
        return PM_GEO_SINGULAR;
    if(rcond) *rcond=lo/hi;
    if(lo/hi<=rcond_min) return PM_GEO_SINGULAR;
    /* Cholesky of the scaled SPD matrix. */
    for(i=0;i<dim;++i) for(j=0;j<=i;++j) {
        double v=m[i][j];
        for(k=0;k<j;++k) v-=l[i][k]*l[j][k];
        if(i==j) {
            if(!(v>0.0) || !pm_geo_finite(v)) return PM_GEO_SINGULAR;
            l[i][j]=sqrt(v);
        } else l[i][j]=v/l[j][j];
    }
    for(i=0;i<dim;++i) {
        double v=rhs[i];
        for(j=0;j<i;++j) v-=l[i][j]*y[j];
        y[i]=v/l[i][i];
    }
    for(i=dim-1;i>=0;--i) {
        double v=y[i];
        for(j=i+1;j<dim;++j) v-=l[j][i]*x[j];
        x[i]=v/l[i][i];
        if(!pm_geo_finite(x[i])) {
            for(j=0;j<3;++j) x[j]=0.0;
            return PM_GEO_INVALID;
        }
    }
    return PM_GEO_OK;
}

static int pm_geo_wls_init(PMGeoWLS *g, int dim)
{
    int i,j;
    g->dim=dim;g->count=0;g->rejected=0;
    for(i=0;i<3;++i) { g->b[i]=0.0;for(j=0;j<3;++j)g->a[i][j]=0.0; }
    return (dim==2 || dim==3)?PM_GEO_OK:PM_GEO_INVALID;
}

/* Add d = neighbour-centre, df = neighbour field minus centre field.
 * A += d*d^T/|d|^2 and b += d*df/|d|^2, computed using normalized d.
 * This is inverse-distance-squared WLS, not an ad-hoc gradient formula.
 * min_distance is in the same length units as d (normally metres).
 */
static int pm_geo_wls_add(PMGeoWLS *g, const double d[3],
                          double df, double min_distance)
{
    double mx=0.0, norm=0.0, r, u[3]={0}, term;
    int i,j;
    if((g->dim!=2 && g->dim!=3) || !pm_geo_finite(df) ||
       !pm_geo_finite(min_distance) || min_distance<0.0) {
        ++g->rejected;return PM_GEO_INVALID;
    }
    for(i=0;i<g->dim;++i) {
        if(!pm_geo_finite(d[i])) { ++g->rejected;return PM_GEO_INVALID; }
        if(fabs(d[i])>mx) mx=fabs(d[i]);
    }
    if(!(mx>0.0)) { ++g->rejected;return PM_GEO_INVALID; }
    for(i=0;i<g->dim;++i) { u[i]=d[i]/mx;norm+=u[i]*u[i]; }
    norm=sqrt(norm);r=mx*norm;
    if(!(r>min_distance) || !pm_geo_finite(r) || !(r>DBL_MIN)) {
        ++g->rejected;return PM_GEO_INVALID;
    }
    term=df/r;
    if(!pm_geo_finite(term)) { ++g->rejected;return PM_GEO_INVALID; }
    for(i=0;i<g->dim;++i) u[i]/=norm;
    for(i=0;i<g->dim;++i) {
        g->b[i]+=u[i]*term;
        for(j=0;j<g->dim;++j) g->a[i][j]+=u[i]*u[j];
    }
    ++g->count;return PM_GEO_OK;
}

static int pm_geo_wls_solve(const PMGeoWLS *g, double grad[3],
                            double rcond_min, double *rcond)
{
    if(g->count<g->dim) {
        grad[0]=grad[1]=grad[2]=0.0;if(rcond)*rcond=0.0;
        return PM_GEO_SINGULAR;
    }
    return pm_geo_solve_sym(g->dim,g->a,g->b,grad,rcond_min,rcond);
}

/* Ordered polygon in 3-D: convex, planar, at least three vertices.
 * normal follows vertex winding. rel_tol is dimensionless and should be
 * chosen for coordinate precision (e.g. 1e-9 in a double mesh).
 * Rejects warped or nonconvex faces; supports collinear intermediate nodes.
 * It is a geometry-audit helper, NOT a substitute for Fluent F_AREA.
 */
static int pm_geo_polygon3(const double (*v)[3], size_t n, double rel_tol,
                           double *area, double normal[3], double centre[3])
{
    double scale=0.0, av[3]={0}, mag, sum=0.0, cg[3]={0};
    size_t i; int k;
    *area=0.0;
    for(k=0;k<3;++k)normal[k]=centre[k]=0.0;
    if(n<3 || !pm_geo_finite(rel_tol) || rel_tol<=0.0) return PM_GEO_INVALID;
    for(i=0;i<n;++i)for(k=0;k<3;++k) {
        double z;
        if(!pm_geo_finite(v[i][k]))return PM_GEO_INVALID;
        z=fabs(v[i][k]-v[0][k]);if(z>scale)scale=z;
    }
    if(!(scale>DBL_MIN))return PM_GEO_SINGULAR;
    for(i=1;i+1<n;++i) {
        double a[3],b[3],c[3];
        for(k=0;k<3;++k) {
            a[k]=(v[i][k]-v[0][k])/scale;
            b[k]=(v[i+1][k]-v[0][k])/scale;
        }
        pm_geo_cross3(a,b,c);for(k=0;k<3;++k)av[k]+=c[k];
    }
    mag=sqrt(pm_geo_dot3(av,av));
    if(!(mag>rel_tol) || !pm_geo_finite(mag))return PM_GEO_SINGULAR;
    for(k=0;k<3;++k)normal[k]=av[k]/mag;
    for(i=0;i<n;++i) {
        double a[3],b[3],c[3],u[3];
        size_t j=(i+1)%n, jj=(i+2)%n, test;
        for(k=0;k<3;++k) {
            u[k]=(v[i][k]-v[0][k])/scale;
            a[k]=(v[j][k]-v[i][k])/scale;
            b[k]=(v[jj][k]-v[j][k])/scale;
        }
        if(fabs(pm_geo_dot3(u,normal))>rel_tol)return PM_GEO_INVALID;
        pm_geo_cross3(a,b,c);
        if(pm_geo_dot3(c,normal)<-rel_tol)return PM_GEO_INVALID;
        /* All vertices must lie inside every oriented edge half-plane;
         * adjacent turn signs alone do not exclude self-crossing stars.
         */
        for(test=0;test<n;++test) {
            for(k=0;k<3;++k)b[k]=(v[test][k]-v[i][k])/scale;
            pm_geo_cross3(a,b,c);
            if(pm_geo_dot3(c,normal)<-rel_tol)return PM_GEO_INVALID;
        }
    }
    for(i=1;i+1<n;++i) {
        double a[3],b[3],c[3],w;
        for(k=0;k<3;++k) {
            a[k]=(v[i][k]-v[0][k])/scale;
            b[k]=(v[i+1][k]-v[0][k])/scale;
        }
        pm_geo_cross3(a,b,c);w=pm_geo_dot3(c,normal);
        if(w < -rel_tol)return PM_GEO_INVALID;
        if(w<0.0)w=0.0;
        sum+=w;
        for(k=0;k<3;++k)cg[k]+=w*(a[k]+b[k])/3.0;
    }
    if(!(sum>rel_tol))return PM_GEO_SINGULAR;
    *area=0.5*sum*scale*scale;
    if(!pm_geo_finite(*area) || !(*area>0.0))return PM_GEO_INVALID;
    for(k=0;k<3;++k)centre[k]=v[0][k]+scale*cg[k]/sum;
    return PM_GEO_OK;
}

static int pm_geo_edge2(const double a[3], const double b[3],
                        double *length, double centre[3], double normal[3])
{
    double dx=b[0]-a[0],dy=b[1]-a[1],scale=fmax(fabs(dx),fabs(dy));
    *length=0.0;normal[0]=normal[1]=normal[2]=0.0;
    centre[0]=a[0]+0.5*dx;centre[1]=a[1]+0.5*dy;centre[2]=0.0;
    if(!pm_geo_finite(scale) || !(scale>DBL_MIN))return PM_GEO_INVALID;
    *length=scale*sqrt((dx/scale)*(dx/scale)+(dy/scale)*(dy/scale));
    normal[0]=dy/(*length);normal[1]=-dx/(*length);
    return pm_geo_finite(*length)?PM_GEO_OK:PM_GEO_INVALID;
}

/* Engineering 3-D extension: directional normal curvature, NOT 1/div(n).
 * grad_normal[i][j] = partial n_i / partial x_j; sw is a section direction.
 * For the wall-normal meniscus section, pass the local unit wall normal as sw
 * (not the wall tangent, which degenerates when the interface is vertical).
 * Project sw into the interface tangent plane.  For a sphere this gives 1/R,
 * while div(n)=2/R.  Return signed kappa; callers must retain their existing
 * magnitude/radius/quality gates and must reject a vanishing tangent direction.
 */
static int pm_geo_directional_curvature(const double n[3],
                                        const double grad_normal[3][3],
                                        const double sw[3], double *kappa)
{
    double nn=pm_geo_dot3(n,n), sn, t[3], tt, q=0.0;
    int i,j;
    *kappa=0.0;
    if(!pm_geo_finite(nn) || fabs(nn-1.0)>1e-6)return PM_GEO_INVALID;
    sn=pm_geo_dot3(sw,n);
    for(i=0;i<3;++i)t[i]=sw[i]-sn*n[i];
    tt=pm_geo_dot3(t,t);
    if(!pm_geo_finite(tt) || tt<=1e-12*pm_geo_dot3(sw,sw))return PM_GEO_SINGULAR;
    for(i=0;i<3;++i)for(j=0;j<3;++j) {
        if(!pm_geo_finite(grad_normal[i][j]))return PM_GEO_INVALID;
        q+=t[i]*grad_normal[i][j]*t[j];
    }
    *kappa=q/tt;
    return pm_geo_finite(*kappa)?PM_GEO_OK:PM_GEO_INVALID;
}

#endif

/* Performance counters do not change the constitutive equations.
 * Detailed phase timers use the same monotonic clock as the callback timers.
 * Fields include packet communication and its waits. Source callbacks and
 * Fluent work outside Adjust/End are not enclosed by these phase timers. */
typedef struct {
 double fields,physics,pair,publish,commit,fast_calls,full_calls;
 double tsat_calls,tsat_hits,psat_calls;
 double rho_evals,rho_hits,ri_evals,ri_hits,geometry_builds;
 double alpha_geometry_hits,alpha_geometry_misses;
} PMPerf;
static PMPerf pm_perf={0};
static double pm_fast_clock(void)
{
#if !RP_HOST
 double value=pmw_now();
 return value>=0.0?value:0.0;
#else
 return 0.0;
#endif
}

#ifndef PM_CORE_H
#define PM_CORE_H
#include <math.h>
#include <float.h>
#define PM_PI 3.1415926535897932384626433832795
enum PMModel { PM_LEE=1, PM_IHF=2, PM_TANASAWA=3, PM_SCHRAGE=4 };
typedef struct {
 double av,rl,rv,T,Ts,pv,kl,kv,gax,gay,gaz,gTx,gTy,gTz,hfg,Rv,ac,fe,fc,cl,cv;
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
/* Same IAPWS inverse and original 80-step bracket. Stop ONLY when
 * floating-point bounds stop changing; no tolerance or approximation.
 * Endpoint pressures are identical constants, evaluated once per process. */
static double pm_tsat_pressure(double p)
{
 double lo=273.16,hi=647.096,mid,oldlo,oldhi;int n;
 static double plo=-1.0,phi=-1.0;
 if(plo<0.0){plo=pm_psat(273.16);phi=pm_psat(647.096);pm_perf.psat_calls+=2.0;}
 if(!pm_finite(p)||p<plo||p>phi)return -1.0;
 pm_perf.tsat_calls+=1.0;
 for(n=0;n<80;n++){
  oldlo=lo;oldhi=hi;mid=0.5*(lo+hi);pm_perf.psat_calls+=1.0;
  if(pm_psat(mid)<p)lo=mid;else hi=mid;
  if(lo==oldlo&&hi==oldhi)break;
 }
 return 0.5*(lo+hi);
}

/* Configurable physical approximation, NOT an algebraically exact speedup. */
static double pm_tsat(double p)
{
#if PM_TSAT_MODE == 1
 if(!pm_finite(p)||p<=0.0||!pm_finite(PM_TSAT_CONST)||
    PM_TSAT_CONST<273.16||PM_TSAT_CONST>647.096)return -1.0;
 return PM_TSAT_CONST;
#else
 return pm_tsat_pressure(p);
#endif
}
static double pm_tsat_reference80(double p)
{
 double lo=273.16,hi=647.096,mid; int n;
 if(!pm_finite(p)||p<pm_psat(lo)||p>pm_psat(hi)) return -1.0;
 for(n=0;n<80;n++) { mid=0.5*(lo+hi); if(pm_psat(mid)<p) lo=mid; else hi=mid; }
 return 0.5*(lo+hi);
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
/* Pure reference properties, NEVER Fluent's transport/donor density.
 * Exact-input keys only: no interpolation, rounded Tsat or time-step lag. */
typedef struct {
 int rho_valid,ri_valid;
 double rho_T,rho_value,ri_T,ri_hfg,ri_Rv,ri_ac,ri_value;
} PMReferenceCache;
static PMReferenceCache pm_reference_cache={0};
static void pm_reset_property_cache(void)
{pm_reference_cache.rho_valid=pm_reference_cache.ri_valid=0;}
static double pm_reference_rhov(double Ts)
{
 double target,value;
#if PM_TSAT_MODE == 1
 target=PM_TSAT_CONST;
#else
 target=Ts;
#endif
 if(!pm_finite(target)||target<273.16||target>647.096)return -1.0;
#if PM_CACHE_PROPERTIES
 if(pm_reference_cache.rho_valid&&target==pm_reference_cache.rho_T){
  pm_perf.rho_hits+=1.0;return pm_reference_cache.rho_value;
 }
#endif
 value=pm_rhov_sat(target);pm_perf.rho_evals+=1.0;
#if PM_CACHE_PROPERTIES
 if(pm_finite(value)&&value>0.0){
  pm_reference_cache.rho_T=target;pm_reference_cache.rho_value=value;pm_reference_cache.rho_valid=1;
 }
#endif
 return value;
}
static double pm_deadband(double d,double eps)
{ return d>eps?d-eps:(d< -eps?d+eps:0.0); }
static double pm_tanasawa_coefficient(double rv,double hfg,double Ts,double Rv,double ac)
{
 if(!pm_finite(rv)||!pm_finite(hfg)||!pm_finite(Ts)||!pm_finite(Rv)||!pm_finite(ac)||
    rv<=0.0||hfg<=0.0||Ts<=0.0||Rv<=0.0||ac<=0.0||ac>1.0) return -1.0;
 {
  static double old_rv=-1.0,old_hfg=-1.0,old_Ts=-1.0,old_Rv=-1.0,old_ac=-1.0,value=-1.0;
  if(rv!=old_rv||hfg!=old_hfg||Ts!=old_Ts||Rv!=old_Rv||ac!=old_ac){
   value=2.0*ac/(2.0-ac)*rv*hfg/sqrt(2.0*PM_PI*Rv*Ts*Ts*Ts);
   old_rv=rv;old_hfg=hfg;old_Ts=Ts;old_Rv=Rv;old_ac=ac;
  }return value;
 }
}
static double pm_cached_film_resistance(double Ts)
{
 double Kt,value;
 if(!pm_finite(Ts)||Ts<273.16||Ts>647.096||!pm_finite(PM_HFG)||PM_HFG<=0.0||
    !pm_finite(PM_RV)||PM_RV<=0.0||!pm_finite(PM_ACCOMMODATION)||
    PM_ACCOMMODATION<=0.0||PM_ACCOMMODATION>1.0)return -1.0;
#if PM_CACHE_PROPERTIES
 if(pm_reference_cache.ri_valid&&Ts==pm_reference_cache.ri_T&&
    PM_HFG==pm_reference_cache.ri_hfg&&PM_RV==pm_reference_cache.ri_Rv&&
    PM_ACCOMMODATION==pm_reference_cache.ri_ac){
  pm_perf.ri_hits+=1.0;return pm_reference_cache.ri_value;
 }
#endif
 Kt=pm_tanasawa_coefficient(pm_reference_rhov(Ts),PM_HFG,Ts,PM_RV,PM_ACCOMMODATION);
 if(!pm_finite(Kt)||Kt<=0.0)return -1.0;
 value=1.0/(PM_HFG*Kt);pm_perf.ri_evals+=1.0;
#if PM_CACHE_PROPERTIES
 if(pm_finite(value)&&value>0.0){
  pm_reference_cache.ri_T=Ts;pm_reference_cache.ri_hfg=PM_HFG;
  pm_reference_cache.ri_Rv=PM_RV;pm_reference_cache.ri_ac=PM_ACCOMMODATION;
  pm_reference_cache.ri_value=value;pm_reference_cache.ri_valid=1;
 }
#endif
 return value;
}
static int pm_prepare_property_cache(void)
{
#if PM_TSAT_MODE == 1
 return pm_reference_rhov(PM_TSAT_CONST)>0.0&&pm_cached_film_resistance(PM_TSAT_CONST)>0.0;
#else
 return 1;
#endif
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
    !pm_finite(a->gax)||!pm_finite(a->gay)||!pm_finite(a->gaz)||a->T<=0.0||a->Ts<=0.0||
    a->av<0.0||a->av>1.0||a->rl<=0.0||a->rv<=0.0||a->hfg<=0.0) return 0.0;
 g=sqrt(a->gax*a->gax+a->gay*a->gay+a->gaz*a->gaz);
 if(model==PM_LEE)
  j=(a->T>=a->Ts?a->fe*(1.0-a->av)*a->rl:a->fc*a->av*a->rv)*(a->T-a->Ts)/a->Ts;
 else if(model==PM_IHF)
  j=-(a->cl*a->kl*(1.0-a->av)+a->cv*a->kv*a->av)*(a->gax*a->gTx+a->gay*a->gTy+a->gaz*a->gTz)/a->hfg;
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
 if(macro==0.0&&film==0.0){*co=0.0;*factor=1.0;return 1;}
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

#if !RP_DOUBLE
#error "PM FINAL requires DOUBLE precision."
#endif
#if PM_GEOMETRY == 3 && RP_2D
#error "Use 3D Fluent for the three-dimensional wrapper."
#endif
#if PM_GEOMETRY != 3 && !RP_2D
#error "Use 2D Fluent for planar/axisymmetric wrappers."
#endif
#if PM_GEOMETRY == 3
#define PM_DIM 3
#define PM_Z(a) ((a)[2])
#else
#define PM_DIM 2
#define PM_Z(a) (0.0)
#endif
#if PM_GEOMETRY == 1
#define PM_INTEGRAL_FACTOR (2.0*PM_PI)
#define PM_MASS_UNIT "kg/s"
#define PM_HEAT_UNIT "W"
#define PM_INVENTORY_UNIT "kg"
#elif PM_GEOMETRY == 2
#define PM_INTEGRAL_FACTOR 1.0
#define PM_MASS_UNIT "kg/(s*m)"
#define PM_HEAT_UNIT "W/m"
#define PM_INVENTORY_UNIT "kg/m"
#else
#define PM_INTEGRAL_FACTOR 1.0
#define PM_MASS_UNIT "kg/s"
#define PM_HEAT_UNIT "W"
#define PM_INVENTORY_UNIT "kg"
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
 * decomposition. Cell keys are (fluid flag, zone id, exact double x/y/z centroid).
 * No remote cell_t, Thread*, face_t or ghost phase values are communicated.
 */
#ifndef PM_RUNTIME_H
#define PM_RUNTIME_H
#include "interface_heat.h"
enum PMCellUDM {PC_INDEX=20,PC_GAX,PC_GAY,PC_GTX,PC_GTY,PC_GA,
 PC_MAC_RAW,PC_MAC,PC_ML_RAW,PC_ML,PC_TOTAL,PC_LIMIT,PC_CO,PC_AOV,
 PC_DELTA,PC_QML,PC_STATUS,PC_CONNECTED,PC_TW,PC_TRIAL,PC_TIME,
 PC_PABS,PC_TSAT,PC_KAPPA,PC_BIRTHS,PC_RHOV_SAT};
enum PMFaceUDM {PF_DELTA=20,PF_ALPHA,PF_STATE,PF_BIRTH,PF_TIME,
 PF_WET_COUNT,PF_GENERATION,PF_DELTA0,PF_SWEEP_COUNT,PF_LAST_SWEEP_T,PF_STATS_TIME,
 PF_SIGNATURE,PF_EVAP,PF_UNUSED33,PF_REWET_COUNT,PF_Q,PF_TW,PF_SPEED,PF_RM,
 PF_CA,PF_REJECT,PF_UNUSED41,PF_RHOL,PF_PREDICTED=45,PF_END_REASON,
 PF_SEED_TIME,PF_ACCEPTED_STEP};
enum PMStartupCellUDM {PC_STARTUP_FACTOR=58,PC_MAC_CONSTITUTIVE,PC_SEED_AGE};
enum PMHeatInterfaceUDM {PC_IH_GEOM=64,PC_IH_ACTIVE,PC_IH_TI,PC_IH_TL,PC_IH_TV,PC_IH_PV,PC_IH_TSAT,PC_IH_ERROR};
/* Face UDM 43/44 are restart fingerprints, 47/48 persist seed time/accepted step. */
enum PMState {PS_UNSEEN=0,PS_WET=1,PS_FILM=2,PS_DRY=3};
typedef struct {
 int owner,fluid,zone,heat_required,heat_seen,transfer_seen;double x,y,z,V,h,av,T,rl,rv,kl,kv,mu,p,Ts;
 int off,nn,first,connected,gradient_ok,normal_ok;double gx,gy,gz,tx,ty,tz,ga,nx,ny,nz,kappa,normal_grad[3][3];
 double macro,ml,mlraw,factor,co,energy,area;
 double energy_diag,energy_Tref;
 double film_factor,ih_pos,ih_neg,lee_h,lee_av,lee_k,lee_scale;
 int ls_gate,ls_bulk,ls_gas;double ls_parent;
 int ih_npolygon,ih_outlet,ih_node_offset,ih_node_count,film_vap_seen;
 PMIHPoint ih_polygon[PM_IH_MAX_VERTICES];
 double udm[PM_UDM_COUNT];
} PMCell;
typedef struct {
 int wall,shadow,ci,si,next,smooth;double x,y,z,A,nx,ny,nz,df,ds,h;
 double wall_mid_x,wall_mid_r,wall_half_length;
 double base,trial,qraw,q,qbase,qfilm,qregular,Tw,speed,Rm,Ca,predicted,
 birth_time,film_duration,conductance,regular_fraction;
 int reject,thermal;
 double hist[PM_UDM_COUNT];
} PMFace;
typedef struct {cell_t c;Thread *t;int gi;} PMLocalCell;
typedef struct {
 face_t f;Thread *t;int gi,solid;cell_t c0;Thread *t0;
 double x,y,z,A,ax,ay,az;
} PMLocalFace;
enum {PM_CN=16,PM_CO=17,PM_CXY=18,PM_CW=PM_CXY+2*PM_IH_MAX_VERTICES+1,
      PM_EW=12,PM_FHDR=16,PM_FW=PM_FHDR+PM_UDM_COUNT-20};
static PMCell *pm_cells=NULL;
static PMFace *pm_faces=NULL;
static PMLocalCell *pm_lc=NULL;
static PMLocalFace *pm_lf=NULL;
static int *pm_neighbors=NULL,*pm_queue=NULL;
/* These indices have a fixed lifetime from pm_start to the next mesh rebuild.
 * The graph and all work lists use the same ordered, global cell indices. */
static int pm_heat_ids[2*PM_MAX_WALL_FACES],pm_heat_count;
static int ls_cache_valid,ls_written_count;
static int ls_written_ids[PM_MAX_CELLS];
static unsigned char ls_cache_key[PM_MAX_CELLS];
static long long ls_cache_hits,ls_cache_misses;
static real *pm_saved_edges=NULL;
static PMIHSegment *pm_ih_edges=NULL;
enum PMMacroVariant {PM_CLOSURE_PROBES,PM_CLOSURE_LEE,PM_CLOSURE_LOCAL_TANA,PM_CLOSURE_LOCAL_STEFAN};
static enum PMMacroVariant pm_macro_variant=PM_LEE_MODE?PM_CLOSURE_LEE:PM_CLOSURE_LOCAL_TANA;
typedef struct {
 PMIHSegment s;
 PMIHPoint normal;
 int end[2][2],host,other,liq,vap,vap_extended,local_offset,local_count;
 double dl,dv;
} PMIHPatch;
typedef struct {
 int cell,side;
 double wd,wd2;
} PMIHSample;
static PMIHSample *pm_ih_local_samples=NULL;
static int pm_ih_local_count=0,pm_ih_local_cap=0;
typedef struct {
 double usable,unresolved,liquid_only,gross_liquid_heat,gross_vapor_heat,evap,cond,max_heat_error;
} PMClosureAudit;
static PMClosureAudit pm_closure_audit;
typedef struct {PMIHPoint point;double weight,alpha;} PMIHNode;
typedef struct {PMIHPoint point;double angle,weight;int cell,node;} PMIHMember;
static PMIHNode *pm_ih_nodes=NULL;
static PMIHMember *pm_ih_members=NULL;
static int pm_ih_nnodes=0,pm_ih_nmembers=0,pm_ih_patch_cap=0;
static PMIHPatch *pm_ih_patches=NULL;
static int *pm_ih_labels=NULL,pm_ih_patch_count=0,pm_ih_cut_rejected=0,pm_ih_cache=0;
static double *pm_ih_alpha=NULL;
static double pm_ih_heat_W=0.0,pm_ih_shadow_area=0.0,pm_ih_limited_kg_s=0.0,pm_ih_discarded_area=0.0;
static double (*pm_gradient_weights)[3]=NULL;
typedef struct {double d[3],w;int valid;} PMEdgeGeometry;
static PMEdgeGeometry *pm_edge_geometry=NULL;
static int pm_geometry_cache_valid=0;
#if PM_CACHE_ALPHA_GEOMETRY
static double *pm_geometry_alpha=NULL;
static int pm_alpha_geometry_valid=0;
#endif
static void pm_prepare_geometry(void);
/* Rank-order permutation + variable-width persistent field buffers.
 * Fluid: T,av,rhol,rhov,kl,kv,mul,pabs,Tsat (9); solid: T,k (2). */
static int *pm_fast_order=NULL,*pm_fast_counts=NULL,*pm_fast_sizes=NULL,*pm_fast_offsets=NULL;
static real *pm_fast_local=NULL,*pm_fast_global=NULL;
static int pm_fast_nr=0,pm_fast_total=0;
static PMCounter pm_fast_audit_step=-1;
static void pm_fast_release(void);
static int pm_nc=0,pm_nt=0,pm_nf=0,pm_nlc=0,pm_nlf=0,pm_ne=0;
static int pm_ready=0,pm_cache_valid=0;
static PMCounter pm_cache_step=-1,pm_cache_iter=-1;
static int pm_fault=0;static char pm_fault_text[256]="";
static int pm_boundary_notice=0,pm_preflight_notice=0;
static int pm_bridge_pending=0,pm_bridge_used=0,pm_bridge_locked=0;
static PMCounter pm_bridge_base_step=-1,pm_adjust_step=-1,pm_seen_step=-1;
static PMCounter pm_committed_step=-1;
static double pm_bridge_base_time=-1.0,pm_seen_time=-1.0;
static void pm_prepare_resume_bridge(Domain *d);
static void pm_refresh_bridge_heat(void);
static void ml_plan_exchange(double end_time,long long step,double dt);
static int ml_plan_matches(long long step,double end_time,double dt);
static int ml_plan_needs_retime(double dt);
static double pm_last_commit=-1.0,pm_cache_time=-1.0,pm_cache_dt=0.0,pm_seed_time=-1.0;
static double pm_heat_net_W=0.0,pm_heat_throughput_W=0.0,pm_heat_max_dT=0.0;
static void pm_physics_update(Domain *d,double when,PMCounter step,double dt);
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
/* Union of pit fluid zones: no global bubble radius/label is stored.
 * Merging components cannot overwrite individual wall-face film history. */
static int pm_seed_cell(int zone)
{
 int i;for(i=0;i<PM_PIT_COUNT;i++)if(zone==pm_pit_zone_ids[i])return 1;
 return 0;
}
static void pm_validate_config(void)
{
 int i,j,count;
 const double finite_values[]={PM_TSAT_CONST,PM_LEE_FE,PM_LEE_FC,PM_ACCOMMODATION,
  PM_HFG,PM_RV,PM_SIGMA,PM_IHF_CL,PM_IHF_CV,PM_ALPHA_MIN,PM_ALPHA_MAX,
  PM_INTERFACE_GRAD_MIN,PM_TEMP_DEADBAND,PM_STARTUP_RAMP_S,PM_MAX_MASS_CO,PM_MAX_DONOR_FRACTION,
  PM_WET_ALPHA_V_MAX,PM_SWEEP_ALPHA_V,PM_REWET_STEPS,PM_MIN_SWEEP_ALPHA_CHANGE,
  PM_MIN_TANGENT_GRAD,PM_CA_MIN,PM_CA_MAX,PM_DRY_DELTA,
  PM_WALL_NORMAL_COS_MIN,PM_MIN_CURVATURE_RADIUS_IN_H,PM_MAX_LOCAL_RM,
  PM_MIN_NORMAL_DISTANCE_RATIO,PM_HEAT_BALANCE_REL_TOL,PM_HEAT_BALANCE_ABS_TOL,PM_GEOM_TOL};
 for(i=0;i<(int)(sizeof(finite_values)/sizeof(finite_values[0]));i++)
  if(!pm_finite(finite_values[i])){pm_die("Nonfinite physical/configuration parameter.");return;}
 if(PM_TEMP_DEADBAND<0.0||PM_STARTUP_RAMP_S<0.0||PM_WET_ALPHA_V_MAX<0.0||
    PM_SWEEP_ALPHA_V<=PM_WET_ALPHA_V_MAX||PM_SWEEP_ALPHA_V>=1.0||
    PM_REWET_STEPS<1||PM_REWET_STEPS>INT_MAX||
    (double)PM_REWET_STEPS!=(double)(int)PM_REWET_STEPS||
    PM_MIN_SWEEP_ALPHA_CHANGE<=0.0||PM_MIN_TANGENT_GRAD<=0.0||
    PM_WALL_NORMAL_COS_MIN< -1.0||PM_WALL_NORMAL_COS_MIN>1.0||
    PM_MIN_CURVATURE_RADIUS_IN_H<=0.0||PM_MAX_LOCAL_RM<=0.0||
    PM_MIN_NORMAL_DISTANCE_RATIO<=0.0||PM_MIN_NORMAL_DISTANCE_RATIO>1.0||
    PM_GEOM_TOL<=0.0||(PM_FILM_ENABLED!=0&&PM_FILM_ENABLED!=1)){
  pm_die("Invalid film/deadband/geometry thresholds; check configuration ranges.");return;
 }
 if((PM_TSAT_MODE!=0&&PM_TSAT_MODE!=1)||
    PM_MODEL_KIND<PM_LEE||PM_MODEL_KIND>PM_SCHRAGE||
    !pm_finite(PM_IHF_CL)||!pm_finite(PM_IHF_CV)||PM_IHF_CL<0.0||PM_IHF_CV<0.0||
    (PM_IHF_TEMP_GATE!=0&&PM_IHF_TEMP_GATE!=1)||
    !pm_finite(PM_MAX_MASS_CO)||PM_MAX_MASS_CO<=0.0||
    !pm_finite(PM_MAX_DONOR_FRACTION)||PM_MAX_DONOR_FRACTION<=0.0||PM_MAX_DONOR_FRACTION>1.0||
    !pm_finite(PM_HFG)||!pm_finite(PM_RV)||!pm_finite(PM_SIGMA)||
    !pm_finite(PM_DRY_DELTA)||PM_DRY_DELTA<0.0||
    !pm_finite(PM_CA_MIN)||!pm_finite(PM_CA_MAX)||PM_CA_MIN<0.0||PM_CA_MAX<=PM_CA_MIN||
    !pm_finite(PM_HEAT_BALANCE_ABS_TOL)||!pm_finite(PM_HEAT_BALANCE_REL_TOL)||
    PM_HEAT_BALANCE_ABS_TOL<0.0||PM_HEAT_BALANCE_REL_TOL<0.0||
    (PM_DIAGNOSTIC_T_GRAD!=0&&PM_DIAGNOSTIC_T_GRAD!=1)||
    !pm_finite(PM_TSAT_CONST)||PM_TSAT_CONST<273.16||PM_TSAT_CONST>647.096||
    !pm_finite(PM_LEE_FE)||!pm_finite(PM_LEE_FC)||PM_LEE_FE<0.0||PM_LEE_FC<0.0||
    !pm_finite(PM_ACCOMMODATION)||PM_ACCOMMODATION<=0.0||PM_ACCOMMODATION>1.0||
    !pm_finite(PM_INTERFACE_GRAD_MIN)||PM_INTERFACE_GRAD_MIN<0.0||
    PM_ALPHA_MIN<0.0||PM_ALPHA_MAX>1.0||PM_ALPHA_MIN>=PM_ALPHA_MAX||
    PM_WALL_COUNT<1||PM_PIT_COUNT<1||PM_HFG<=0.0||PM_RV<=0.0||PM_SIGMA<=0.0||
    PM_LIQUID_INDEX<0||PM_LIQUID_INDEX>1||PM_VAPOR_INDEX<0||PM_VAPOR_INDEX>1||
    PM_LIQUID_INDEX==PM_VAPOR_INDEX){
  pm_die("Invalid physical/model configuration: Tsat, Lee rates, accommodation, interface band/gradient, phase indices or zone counts.");return;
 }
 if(!PM_CONFIG_CONFIRMED)pm_die("Confirm YOUR 3D wall/shadow and pit-zone IDs; 2D screenshot IDs cannot be assumed in 3D.");
 for(i=0;i<PM_WALL_COUNT;i++) {
  if(pm_wall_ids[i]<=0||pm_shadow_ids[i]<=0||pm_wall_ids[i]==pm_shadow_ids[i])pm_die("Invalid wall/shadow IDs.");
  for(j=0;j<i;j++)
   if(pm_wall_ids[i]==pm_wall_ids[j]||pm_wall_ids[i]==pm_shadow_ids[j]||
      pm_shadow_ids[i]==pm_wall_ids[j]||pm_shadow_ids[i]==pm_shadow_ids[j])
    pm_die("Repeated wall/shadow ID.");
 }
 for(j=0;j<PM_PIT_COUNT;j++){
  int vapor=0;count=0;
  if(pm_pit_zone_ids[j]<=0)pm_die("Positive pit FLUID zone IDs required.");
  for(i=0;i<j;i++)if(pm_pit_zone_ids[i]==pm_pit_zone_ids[j])pm_die("Duplicate pit seed zone.");
  for(i=0;i<pm_nc;i++)if(pm_cells[i].zone==pm_pit_zone_ids[j]){
   count++;if(pm_cells[i].av>PM_ALPHA_MIN)vapor++;
  }
  if(!count)pm_die("Configured pit fluid zone missing globally.");
  if(pm_rank()==0&&!vapor)Message("[PM FINAL] Pit fluid zone %d has no vapor above alpha-min. Patch a nucleus if intended; no automatic nucleation/film.\n",pm_pit_zone_ids[j]);
 }
}
/* Exact binary configuration fingerprint (two 32-bit hashes) in face
 * UDM43/44; includes constitutive parameters and seed/wall arrays.
 * Numeric values, not comments, determine restart compatibility. */
static void pm_hash_bytes(uint32_t *h,const void *v,size_t n,uint32_t prime)
{
 const unsigned char *b=(const unsigned char*)v;size_t j;
 for(j=0;j<n;j++){*h^=b[j];*h*=prime;}
}
static void pm_config_hash(double out[2])
{
 uint32_t h1=2166136261u,h2=2246822519u;int i;
 const double values[]={PM_GEOMETRY,PM_MODEL_KIND,PM_TSAT_MODE,PM_TSAT_CONST,
  PM_LEE_FE,PM_LEE_FC,PM_ACCOMMODATION,PM_HFG,PM_RV,PM_SIGMA,
  PM_IHF_CL,PM_IHF_CV,PM_IHF_TEMP_GATE,
  PM_ALPHA_MIN,PM_ALPHA_MAX,PM_INTERFACE_GRAD_MIN,PM_TEMP_DEADBAND,PM_STARTUP_RAMP_S,PM_MAX_MASS_CO,PM_MAX_DONOR_FRACTION,
  PM_WET_ALPHA_V_MAX,PM_SWEEP_ALPHA_V,PM_REWET_STEPS,PM_MIN_SWEEP_ALPHA_CHANGE,
  PM_MIN_TANGENT_GRAD,PM_CA_MIN,PM_CA_MAX,PM_DRY_DELTA,
  PM_WALL_NORMAL_COS_MIN,PM_MIN_CURVATURE_RADIUS_IN_H,PM_MAX_LOCAL_RM,
  PM_MIN_NORMAL_DISTANCE_RATIO,PM_FILM_ENABLED,PM_WALL_COUNT,PM_PIT_COUNT,
  PM_MACRO_CLOSURE,PM_MACRO_TSAT_PRESSURE,PM_IH_CUT_MIN,PM_IH_PROBE_PURE,PM_IH_DONOR_FRACTION,PM_IH_VAPOR_REACH_M,PM_IH_VAPOR_BOX_M,PM_IH_VAPOR_HOPS,
  PM_LIQUID_INDEX,PM_VAPOR_INDEX};
 pm_hash_bytes(&h1,values,sizeof(values),16777619u);pm_hash_bytes(&h2,values,sizeof(values),3266489917u);
 for(i=0;i<PM_WALL_COUNT;i++){
  pm_hash_bytes(&h1,&pm_wall_ids[i],sizeof(int),16777619u);pm_hash_bytes(&h2,&pm_wall_ids[i],sizeof(int),3266489917u);
  pm_hash_bytes(&h1,&pm_shadow_ids[i],sizeof(int),16777619u);pm_hash_bytes(&h2,&pm_shadow_ids[i],sizeof(int),3266489917u);
 }
 for(i=0;i<PM_PIT_COUNT;i++){
  pm_hash_bytes(&h1,&pm_pit_zone_ids[i],sizeof(int),16777619u);pm_hash_bytes(&h2,&pm_pit_zone_ids[i],sizeof(int),3266489917u);
 }
 out[0]=(double)h1;out[1]=(double)h2;
}
static int pm_history_config(PMFace *w,int resume)
{
 double h[2];pm_config_hash(h);
 if(resume&&(w->hist[43]!=h[0]||w->hist[44]!=h[1])){
  pm_die("FINAL configuration/model/geometry differs from saved film history. Do NOT resume another variant.");return 0;
 }
 if(!resume){w->hist[43]=h[0];w->hist[44]=h[1];}
 return 1;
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
 double tol;
 if(!pm_finite(a)||!pm_finite(b)||!pm_finite(dt)||dt<=0.0)return 0;
 /* Most solver reads have the identical saved double. Keep the exact
  * original tolerance for values that differ by a rounding bit. */
 if(a==b)return 1;
 tol=pm_min(64.0*DBL_EPSILON*pm_max(1.0,pm_max(fabs(a),fabs(b))),1.0e-7*dt);
 return fabs(a-b)<=tol;
}
static int pm_dt_equal(double a,double b)
{
 return pm_finite(a)&&pm_finite(b)&&a>0.0&&b>0.0&&fabs(a-b)<=1.0e-12*pm_max(a,b);
}
static int pm_accepted_view(double when,PMCounter step,double dt)
{
 return step==pm_committed_step&&pm_clock_equal(when,pm_last_commit,dt);
}
static int pm_next_interval(double when,PMCounter step,double dt)
{
 double target=pm_last_commit+dt;
 return pm_committed_step>=0&&pm_committed_step<PM_MAX_EXACT_SAVED_STEP&&
        step==pm_committed_step+1&&target>pm_last_commit&&pm_clock_equal(when,target,dt);
}
static int pm_bridge_view(double when,PMCounter step,double dt)
{
 if(!pm_dt_equal(dt,pm_cache_dt))return 0;
 if(step==pm_cache_step&&pm_clock_equal(when,pm_cache_time,dt))return 2;
 return step==pm_bridge_base_step&&pm_clock_equal(when,pm_bridge_base_time,dt)?1:0;
}
/* Average of 3*s^2-2*s^3 over the part of this physical interval in
 * the start-up window, plus the unscaled tail if it ends after the window.
 * Polynomial form avoids subtracting nearly equal antiderivatives. */
static void pm_invalidate_runtime(void)
{
 pm_heat_count=ls_cache_valid=ls_written_count=0;
 pm_geometry_cache_valid=0;pm_ih_cache=0;pm_reset_property_cache();
#if PM_CACHE_ALPHA_GEOMETRY
 pm_alpha_geometry_valid=0;
#endif
 pm_ready=pm_cache_valid=0;pm_cache_step=pm_cache_iter=-1;
 pm_cache_time=-1.0;pm_cache_dt=0.0;pm_last_commit=pm_seed_time=-1.0;
 pm_bridge_pending=pm_bridge_used=pm_bridge_locked=0;
 pm_bridge_base_step=pm_adjust_step=pm_seen_step=pm_committed_step=-1;
 pm_bridge_base_time=pm_seen_time=-1.0;
}
static void pm_free_mesh(void)
{
 free(pm_ih_local_samples);pm_ih_local_samples=NULL;
 pm_ih_local_count=pm_ih_local_cap=0;
 pm_fast_release();
 free(pm_cells);free(pm_faces);free(pm_neighbors);free(pm_queue);
 free(pm_ih_edges);pm_ih_edges=NULL;
 free(pm_ih_patches);pm_ih_patches=NULL;pm_ih_patch_cap=0;
 free(pm_ih_members);pm_ih_members=NULL;pm_ih_nmembers=0;
 free(pm_ih_nodes);pm_ih_nodes=NULL;pm_ih_nnodes=0;
 free(pm_ih_labels);pm_ih_labels=NULL;
 free(pm_ih_alpha);pm_ih_alpha=NULL;pm_ih_patch_count=0;pm_ih_cache=0;
 free(pm_lc);free(pm_lf);free(pm_saved_edges);free(pm_gradient_weights);pm_gradient_weights=NULL;
 free(pm_edge_geometry);pm_edge_geometry=NULL;pm_geometry_cache_valid=0;
#if PM_CACHE_ALPHA_GEOMETRY
 free(pm_geometry_alpha);pm_geometry_alpha=NULL;
#endif
 pm_cells=NULL;pm_faces=NULL;pm_neighbors=NULL;pm_queue=NULL;
 pm_lc=NULL;pm_lf=NULL;pm_saved_edges=NULL;
 pm_nc=pm_nt=pm_nf=pm_ne=pm_nlc=pm_nlf=0;
 pm_ready=pm_cache_valid=0;pm_cache_step=pm_cache_iter=-1;
 pm_boundary_notice=pm_preflight_notice=0;pm_invalidate_runtime();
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
{{
 const double *u=(const double*)a,*v=(const double*)b;
 int c=pm_keycmp(u,v,4);if(c)return c;
 return (u[15]>v[15])-(u[15]<v[15]);
}}
static int pm_edgecmp(const void *a,const void *b)
{{
 const double *u=(const double*)a,*v=(const double*)b;int i;
 const int order[PM_EW]={0,1,2,6,3,4,5,7,8,9,10,11};
 for(i=0;i<PM_EW;i++){int k=order[i];if(u[k]<v[k])return -1;if(u[k]>v[k])return 1;}return 0;
}}
static int pm_facetcmp(const void *a,const void *b)
{{
 const double *u=(const double*)a,*v=(const double*)b;int c=pm_keycmp(u,v,3);
 return c?c:(u[10]>v[10])-(u[10]<v[10]);
}}
/* Cell key order: fluid cells first, then solids, each sorted zone/x/y/z. */
static int pm_find(int fluid,int zone,double x,double y,double z)
{
 int lo=0,hi=pm_nt-1,m,cmp;double a[5],b[5];
 a[0]=fluid?0.0:1.0;a[1]=zone;a[2]=x;a[3]=y;a[4]=z;
 while(lo<=hi){m=lo+(hi-lo)/2;b[0]=pm_cells[m].fluid?0.0:1.0;
  b[1]=pm_cells[m].zone;b[2]=pm_cells[m].x;b[3]=pm_cells[m].y;b[4]=pm_cells[m].z;
  cmp=pm_keycmp(a,b,5);if(!cmp)return m;if(cmp<0)hi=m-1;else lo=m+1;
 }return -1;
}
/* Opposite-side ghosts of hanging leaf faces can differ by rounding
 * from the owning centroid. Accept only one same-zone owner within roundoff. */
static int pm_find_leaf_cell(int fluid,int zone,double x,double y,double z)
{
 int i,lo=fluid?0:pm_nc,end=fluid?pm_nc:pm_nt,hi=end;
 int found=pm_find(fluid,zone,x,y,z);
 double ex=64.0*DBL_EPSILON*pm_max(1.0e-3,fabs(x));
 double ey=64.0*DBL_EPSILON*pm_max(1.0e-3,fabs(y));
 double ez=64.0*DBL_EPSILON*pm_max(1.0e-3,fabs(z));
 if(found>=0)return found;
 if(!pm_finite(x)||!pm_finite(y)||!pm_finite(z))return -1;
 while(lo<hi){
  int mid=lo+(hi-lo)/2;
  const PMCell *p=&pm_cells[mid];
  if(p->zone<zone||(p->zone==zone&&p->x<x-ex))lo=mid+1;
  else hi=mid;
 }
 for(i=lo;i<end;i++){
  const PMCell *p=&pm_cells[i];
  if(p->zone!=zone||p->x>x+ex)break;
  if(fabs(p->x-x)<=ex&&fabs(p->y-y)<=ey&&fabs(p->z-z)<=ez){
   if(found>=0)return -1;
   found=i;
  }
 }
 return found;
}
static int pm_index(cell_t c,Thread *t)
{
 real x[ND_ND];double key;int i;
 if(!t||PARENT_CELL_THREAD_P(t)||NULL_CELL_P(c))return -1;
 C_CENTROID(x,c,t);
 /* O(1) validated published ID; ghosts and stale/old UDMs fall back to
  * the exact zone/type/xyz search, never trust UDM20 blindly. */
 if(pm_cells&&pm_has_udm(t)){
  key=C_UDMI(c,t,PC_INDEX);
  if(pm_finite(key)&&key>=1.0&&key<=(double)pm_nt){
   i=(int)key-1;
   if(key==(double)(i+1)&&pm_cells[i].zone==THREAD_ID(t)&&
      pm_cells[i].fluid==!!FLUID_THREAD_P(t)&&pm_cells[i].x==x[0]&&
      pm_cells[i].y==x[1]&&pm_cells[i].z==PM_Z(x))return i;
  }
 }
 return pm_find_leaf_cell(FLUID_THREAD_P(t),THREAD_ID(t),x[0],x[1],PM_Z(x));
}
static int pm_other(cell_t c,Thread *t,face_t f,Thread *ft,cell_t *cn,Thread **tn)
{
 Thread *t0,*t1;
 if(BOUNDARY_FACE_THREAD_P(ft))return 0;
 t0=F_C0_THREAD(f,ft);t1=F_C1_THREAD(f,ft);
 if(!t0||!t1||PARENT_CELL_THREAD_P(t0)||PARENT_CELL_THREAD_P(t1))return 0;
 if(t0==t&&F_C0(f,ft)==c){*cn=F_C1(f,ft);*tn=t1;}
 else if(t1==t&&F_C1(f,ft)==c){*cn=F_C0(f,ft);*tn=t0;}
 else return 0;
 return !NULL_CELL_P(*cn)&&FLUID_THREAD_P(*tn);
}
/* The Fluent single_or_child_face_loop handles only the immediate children.
 * Traverse active leaf segments in Fluent child order without counting any
 * coincident parent geometry. A child or its thread may be absent on a rank. */
#define PM_MAX_HANGING_FACE_DEPTH 32
typedef struct {
 face_t face;
 Thread *thread;
 int next_child;
 int child_count;
} PMFaceParent;
typedef struct {
 PMFaceParent parents[PM_MAX_HANGING_FACE_DEPTH];
 face_t face;
 Thread *thread;
 int depth;
 int max_depth;
} PMFaceLeaves;
static void pm_face_leaves_begin(PMFaceLeaves *leaves,face_t face,Thread *thread)
{
 leaves->face=face;
 leaves->thread=thread;
 leaves->depth=0;
 leaves->max_depth=0;
}
/* 1 returns a leaf, 0 ends this root face, -1 flags broken parent topology. */
static int pm_face_leaves_next(PMFaceLeaves *leaves,face_t *leaf,Thread **leaf_thread)
{
 face_t face;
 Thread *thread;
 PMFaceParent *parent;
 int child,count,i;
 for(;;){
  if(leaves->thread){
   face=leaves->face;
   thread=leaves->thread;
   leaves->thread=NULL;
  }else{
   if(!leaves->depth)return 0;
   parent=&leaves->parents[leaves->depth-1];
   if(parent->next_child==parent->child_count){
    leaves->depth--;
    continue;
   }
   child=parent->next_child++;
   face=F_CHILD(parent->face,parent->thread,child);
   if(NULL_FACE_P(face))continue;
   thread=F_CHILD_THREAD(parent->face,parent->thread,child);
   if(!thread)continue;
  }
  if(!PARENT_FACE_THREAD_P(thread)){
   *leaf=face;
   *leaf_thread=thread;
   if(leaves->depth>leaves->max_depth)leaves->max_depth=leaves->depth;
   return 1;
  }
  if(leaves->depth>=PM_MAX_HANGING_FACE_DEPTH||
     !SV_ALLOCATED_P(thread,SV_CHILD)||!SV_ALLOCATED_P(thread,SV_CHILD_THREAD))return -1;
  count=F_NKIDS(face,thread);
  if(count<1||count>MAX_KIDS_PER_FACE)return -1;
  for(i=0;i<leaves->depth;i++)
   if(leaves->parents[i].face==face&&leaves->parents[i].thread==thread)return -1;
  parent=&leaves->parents[leaves->depth++];
  parent->face=face;
  parent->thread=thread;
  parent->next_child=0;
  parent->child_count=count;
 }
 return 0;
}
static int pm_selected(int id,int *solid)
{
 int i;for(i=0;i<PM_WALL_COUNT;i++){
  if(id==pm_wall_ids[i]){*solid=0;return i;}
  if(id==pm_shadow_ids[i]){*solid=1;return i;}
 }return -1;
}
/* Fluent leaf nodes are sorted in meridional orientation, and their once-
 * revolved volume is checked against the solver. No metric fallback exists. */
static int pm_ih_cell_geometry(PMCell *cell,const real *packet)
{
 double angle[PM_IH_MAX_VERTICES];
 int i,n=(int)packet[PM_CN];
 if(n<3||n>PM_IH_MAX_VERTICES)return 0;
 cell->ih_npolygon=n;cell->ih_outlet=packet[PM_CO]!=0.0;
 for(i=0;i<n;i++){
  PMIHPoint q={packet[PM_CXY+2*i],packet[PM_CXY+2*i+1]};
  double theta=atan2(q.r-cell->y,q.x-cell->x);
  int j=i;
  if(q.r<0.0)return 0;
  while(j>0&&angle[j-1]>theta){
   angle[j]=angle[j-1];cell->ih_polygon[j]=cell->ih_polygon[j-1];j--;
  }
  angle[j]=theta;cell->ih_polygon[j]=q;
 }
 for(i=0;i<n;i++){
  PMIHPoint a=cell->ih_polygon[i],b=cell->ih_polygon[(i+1)%n],c=cell->ih_polygon[(i+2)%n];
  double wedge=(b.x-a.x)*(c.r-b.r)-(b.r-a.r)*(c.x-b.x);
  if(wedge < -1e-9*cell->h*cell->h)return 0;
 }
 return fabs(pm_ih_volume(cell->ih_polygon,n)-cell->V)<=1.0e-6*cell->V;
}
/* Repack owned geometry each synchronized call: fixed topology, ownership,
 * conformality and exact key invariants are checked, not silently assumed. */
static int pm_collect_full(Domain *d,int build)
{
 Thread *t,*ft,*ft_parent,*tn,*tl,*tv;cell_t c,cn;face_t f,parent;
 int nc=0,ne=0,nf=0,i,j,k,n,leaf_status,max_leaf_depth=0,s,solid,pair;
 PMFaceLeaves leaves;
 int gc=0,ge=0,gf=0,idx,ci,si,match,best,fc=0,badfields=0,wallcounts[PM_WALL_COUNT]={0};
 real *lc=NULL,*le=NULL,*lf=NULL,*ac=NULL,*ae=NULL,*af=NULL,*v;
 real x[ND_ND],a[ND_ND],xn[ND_ND];
 double x0,y0,x1,y1,tri,area,vol,am,dx,dy,dz,dist,edge_length;
 if(!d||!Data_Valid_P()||N_UDM<PM_UDM_COUNT)pm_die("Initialize and patch first; allocate 72 GLOBAL cell/face UDMs.");
 if(!pm_gate("collect precondition"))return 0;
 if(build){fprintf(stderr,"[PM-HN rank %d] count leaf graph\n",pm_rank());fflush(stderr);}
 thread_loop_c(t,d){
  if(PARENT_CELL_THREAD_P(t))continue;
  if(!FLUID_THREAD_P(t)&&!SOLID_THREAD_P(t))continue;
  begin_c_loop_int(c,t){
   if(!pm_owned(c,t)){pm_die("Interior cell is not locally owned.");continue;}
   nc++;
   if(!pm_has_udm(t))pm_die("Missing UDM storage on an owned fluid/solid cell thread.");
   if(FLUID_THREAD_P(t)){
    if(THREAD_SUB_THREADS(t)==NULL)pm_die("Fluid must be a mixture thread with two phases.");
    c_face_loop(c,t,n){
     parent=C_FACE(c,t,n);ft_parent=C_FACE_THREAD(c,t,n);
     if(NULL_FACE_P(parent)||!ft_parent){pm_die("Invalid cell face reference.");continue;}
     pm_face_leaves_begin(&leaves,parent,ft_parent);
     while((leaf_status=pm_face_leaves_next(&leaves,&f,&ft))>0)
      if(pm_other(c,t,f,ft,&cn,&tn))ne++;
     if(leaf_status<0)pm_die("Invalid parent topology in phase-change graph count.");
     if(leaves.max_depth>max_leaf_depth)max_leaf_depth=leaves.max_depth;
    }
   }
  }end_c_loop_int(c,t)
 }
 if(build){
  fprintf(stderr,"[PM-HN rank %d] max active face leaf depth=%d\n",pm_rank(),max_leaf_depth);
  fflush(stderr);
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
 if(build){fprintf(stderr,"[PM-HN rank %d] pack leaf graph, nc=%d ne=%d\n",pm_rank(),nc,ne);fflush(stderr);}
 i=j=k=0;
 thread_loop_c(t,d){
  if(PARENT_CELL_THREAD_P(t))continue;
  if(!FLUID_THREAD_P(t)&&!SOLID_THREAD_P(t))continue;
  begin_c_loop_int(c,t){
   v=lc+i*PM_CW;C_CENTROID(x,c,t);
   if(build){pm_lc[i].c=c;pm_lc[i].t=t;}
   else if(pm_lc[i].c!=c||pm_lc[i].t!=t)pm_die("Local cell ordering changed.");
   v[0]=FLUID_THREAD_P(t)?0:1;v[1]=THREAD_ID(t);v[2]=x[0];v[3]=x[1];v[4]=C_VOLUME(c,t);
   v[15]=PM_Z(x);v[6]=C_T(c,t);v[10]=FLUID_THREAD_P(t)?0.0:C_K_L(c,t);v[14]=pm_rank();
   area=vol=0.0;
   /* At a hanging edge, integrate and connect the actual child faces.
    * The geometrically coincident parent is an inactive topology record. */
   c_face_loop(c,t,n){
    parent=C_FACE(c,t,n);ft_parent=C_FACE_THREAD(c,t,n);
    if(NULL_FACE_P(parent)||!ft_parent){pm_die("Invalid cell face reference.");continue;}
    pm_face_leaves_begin(&leaves,parent,ft_parent);
    while((leaf_status=pm_face_leaves_next(&leaves,&f,&ft))>0){
#if PM_GEOMETRY == 3
    /* Convex conformal polyhedron: sum face pyramids. Fluent's 3D metric
     * is authoritative; no planar edge or radial volume assumptions. */
    F_AREA(a,f,ft);F_CENTROID(xn,f,ft);
    am=sqrt(a[0]*a[0]+a[1]*a[1]+PM_Z(a)*PM_Z(a));
    if(!pm_finite(am)||am<=0.0){pm_die("Invalid 3D face area.");continue;}
    vol+=fabs((xn[0]-x[0])*a[0]+(xn[1]-x[1])*a[1]+(PM_Z(xn)-PM_Z(x))*PM_Z(a))/3.0;
#else
    if(F_NNODES(f,ft)!=2){pm_die("2D geometry requires 2-node edges.");continue;}
    if(THREAD_ID(ft)==PM_IH_OUTLET&&THREAD_TYPE(ft)==THREAD_F_POUTLET)v[PM_CO]=1.0;
    x0=NODE_X(F_NODE(f,ft,0));y0=NODE_Y(F_NODE(f,ft,0));
    x1=NODE_X(F_NODE(f,ft,1));y1=NODE_Y(F_NODE(f,ft,1));
    tri=0.5*fabs((x0-x[0])*(y1-x[1])-(x1-x[0])*(y0-x[1]));
    area+=tri;
#if PM_GEOMETRY == 1
    vol+=tri*(x[1]+y0+y1)/3.0;
#else
    vol+=tri;
#endif
    edge_length=sqrt((x1-x0)*(x1-x0)+(y1-y0)*(y1-y0));
    F_AREA(a,f,ft);am=sqrt(a[0]*a[0]+a[1]*a[1]+PM_Z(a)*PM_Z(a));
#if PM_GEOMETRY == 1
    edge_length*=0.5*(y0+y1);
#endif
    if(!pm_finite(am)||!pm_finite(edge_length)||edge_length<0.0||
       fabs(am-edge_length)>1.0e-6*pm_max(edge_length,1.0e-30))
     pm_die("2D face metric mismatch: choose the matching Planar/Axisymmetric wrapper.");
#endif
    if(FLUID_THREAD_P(t)&&pm_other(c,t,f,ft,&cn,&tn)){
     real *e=le+j++*PM_EW;C_CENTROID(xn,cn,tn);
     e[0]=THREAD_ID(t);e[1]=x[0];e[2]=x[1];e[3]=THREAD_ID(tn);e[4]=xn[0];e[5]=xn[1];
     e[6]=PM_Z(x);e[7]=PM_Z(xn);
     if(x0>x1||(x0==x1&&y0>y1)){e[8]=x1;e[9]=y1;e[10]=x0;e[11]=y0;}
     else{e[8]=x0;e[9]=y0;e[10]=x1;e[11]=y1;}
    }
    }
    if(leaf_status<0)pm_die("Invalid parent topology in phase-change graph geometry.");
   }
   if(!pm_finite(vol)||!pm_finite(v[4])||vol<=0.0||v[4]<=0.0||
      fabs(vol-v[4])>1.0e-6*v[4])pm_die("Convex cell volume does not match configured geometry.");
#if PM_GEOMETRY == 1
   if(x[1]<0.0)pm_die("Axisymmetric mesh requires nonnegative radial y.");
#endif
#if PM_GEOMETRY == 3
   v[5]=pow(v[4],1.0/3.0);
#else
   v[5]=sqrt(area);
#endif
   if(FLUID_THREAD_P(t)){
    tl=THREAD_SUB_THREAD(t,PM_LIQUID_INDEX);tv=THREAD_SUB_THREAD(t,PM_VAPOR_INDEX);
    if(tl==NULL||tv==NULL){pm_die("Require liquid phase 0, vapor phase 1.");}
    else{
     v[PM_CW-1]=C_UDMI(c,t,71);v[7]=C_VOF(c,tv);v[8]=C_R(c,tl);v[9]=C_R(c,tv);v[10]=C_K_L(c,tl);
     v[11]=C_K_L(c,tv);v[12]=C_MU_L(c,tl);v[13]=C_P(c,t)+pm_operating_pressure;
    }
   }
   if(FLUID_THREAD_P(t)){
    s=C_NNODES(c,t);
    if(s<3||s>PM_IH_MAX_VERTICES)pm_die("Unsupported axisymmetric leaf vertex count.");
    else{
     v[PM_CN]=s;
     for(n=0;n<s;n++){Node *node=C_NODE(c,t,n);v[PM_CXY+2*n]=NODE_X(node);v[PM_CXY+2*n+1]=NODE_Y(node);}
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
   v[3]=THREAD_ID(THREAD_T0(t));v[4]=x[0];v[5]=x[1];v[6]=solid;v[10]=PM_Z(xn);v[11]=PM_Z(x);
   F_AREA(a,f,t);am=sqrt(a[0]*a[0]+a[1]*a[1]+PM_Z(a)*PM_Z(a));
   if(am<=0.0){pm_die("Zero selected wall area.");am=1.0;}
   v[7]=am;v[8]=a[0]/am;v[9]=a[1]/am;v[12]=PM_Z(a)/am;
   if(F_NNODES(f,t)!=2)pm_die("Selected axisymmetric wall must have two end points.");
   else{
    x0=NODE_X(F_NODE(f,t,0));y0=NODE_Y(F_NODE(f,t,0));
    x1=NODE_X(F_NODE(f,t,1));y1=NODE_Y(F_NODE(f,t,1));
    v[13]=0.5*(x0+x1);v[14]=0.5*(y0+y1);v[15]=0.5*hypot(x1-x0,y1-y0);
   }
   if(!!FLUID_THREAD_P(THREAD_T0(t))==!!solid)pm_die("Wrong fluid/solid side in configured wall IDs.");
   if(THREAD_SHADOW(t)==NULL||THREAD_ID(THREAD_SHADOW(t))!=(solid?pm_wall_ids[pair]:pm_shadow_ids[pair]))pm_die("Configured wall-shadow pairing is not the Fluent shadow pairing.");
   for(s=20;s<PM_UDM_COUNT;s++)v[PM_FHDR+s-20]=solid?0.0:F_UDMI(f,t,s);
   if(build){pm_lf[k].f=f;pm_lf[k].t=t;pm_lf[k].solid=solid;}
   else if(pm_lf[k].f!=f||pm_lf[k].t!=t)pm_die("Local face ordering changed.");
   for(s=0;s<PM_FHDR;s++)if(!pm_finite(v[s]))pm_die("Nonfinite owned-face geometry.");
   k++;
  }end_f_loop(f,t)
 }
 if(i!=nc||j!=ne||k!=nf)pm_die("Owner packet count mismatch.");
 if(!pm_gate("owner packet extraction"))goto done;
 if(build){fprintf(stderr,"[PM-HN rank %d] gathered owner packets next\n",pm_rank());fflush(stderr);}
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
  pm_ih_edges=(PMIHSegment*)calloc((size_t)(ge?ge:1),sizeof(PMIHSegment));
  if(!pm_cells||!pm_faces||!pm_queue||!pm_neighbors||!pm_saved_edges||!pm_ih_edges)pm_die("Global graph allocation failed.");
 }else if(gc!=pm_nt||fc!=pm_nc||ge!=pm_ne||gf!=2*pm_nf)pm_die("Global geometry count changed.");
 if(!pm_gate("global geometry allocation"))goto done;
 for(i=0;i<gc;i++){
  PMCell *p=&pm_cells[i];v=ac+i*PM_CW;
  if(build){p->fluid=v[0]==0.0;p->zone=(int)v[1];p->x=v[2];p->y=v[3];p->z=v[15];p->V=v[4];p->h=v[5];p->first=-1;}
  else if(p->zone!=(int)v[1]||p->x!=v[2]||p->y!=v[3]||p->z!=v[15]||p->V!=v[4]||p->h!=v[5])pm_die("Fixed cell geometry/key changed.");
  if(build){
   p->owner=(int)v[14];p->ls_parent=v[PM_CW-1];
   if(p->fluid&&!pm_ih_cell_geometry(p,v))pm_die("Axisymmetric interface sheet rejected a leaf polygon or mismatched its Fluent volume.");
  }
  else if(p->owner!=(int)v[14])pm_die("Fixed cell owner rank changed; reload and resume.");
  p->T=v[6];p->kl=v[10];
  if(p->fluid){
   p->av=v[7];p->rl=v[8];p->rv=v[9];p->kv=v[11];p->mu=v[12];p->p=v[13];
   if(p->av< -1.0e-7||p->av>1.0000001||p->T<273.16||p->T>647.096||p->rl<=0||p->rv<=0||p->kl<=0||p->kv<=0||p->mu<=0){
    if(pm_rank()==0&&badfields<8)Message("[PM-P FINAL FIELD] owner=%d zone=%d x=%.17g y=%.17g T=%.17g av=%.17g rhol=%.17g rhov=%.17g kl=%.17g kv=%.17g mul=%.17g pabs=%.17g\n",
     (int)v[14],p->zone,p->x,p->y,p->T,p->av,p->rl,p->rv,p->kl,p->kv,p->mu,p->p);
    badfields++;pm_die("Invalid fluid fields or water temperature outside saturation correlation range; see FINAL FIELD.");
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
   while(k<ge&&ae[k*PM_EW]==p->zone&&ae[k*PM_EW+1]==p->x&&ae[k*PM_EW+2]==p->y&&ae[k*PM_EW+6]==p->z){
    v=ae+k*PM_EW;idx=pm_find_leaf_cell(1,(int)v[3],v[4],v[5],v[7]);
    if(idx<0||idx==i){
     if(!pm_fault&&pm_rank()==0){
      int row;double nearest=1.0e10;const PMCell *q=NULL;
      for(row=0;row<pm_nc;row++)if(pm_cells[row].zone==(int)v[3]){
       const PMCell *try_cell=&pm_cells[row];
       double d=fabs(try_cell->x-v[4])+fabs(try_cell->y-v[5])+fabs(try_cell->z-v[7]);
       if(d<nearest){nearest=d;q=try_cell;}
      }
      fprintf(stderr,"[PM-HN] bad adjacency owner=%d(%d %.17g %.17g %.17g), requested=(%d %.17g %.17g %.17g) idx=%d closest d1=%.17g nearest=(%.17g %.17g %.17g)\n",
       i,p->zone,p->x,p->y,p->z,(int)v[3],v[4],v[5],v[7],idx,nearest,q?q->x:0.0,q?q->y:0.0,q?q->z:0.0);
      fflush(stderr);
     }
     pm_die("Unmapped/self fluid adjacency: periodic/nonconformal connection unsupported.");
    }
    pm_ih_edges[k].a=(PMIHPoint){v[8],v[9]};
    pm_ih_edges[k].b=(PMIHPoint){v[10],v[11]};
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
 }else if(memcmp(pm_saved_edges,ae,(size_t)ge*PM_EW*sizeof(real))!=0){
  /* Rebuilt ghost centroids can differ in their last bits. Compare the
   * resolved owner-neighbor graph when raw edge packets no longer agree. */
  k=0;
  for(i=0;i<pm_nc&&!pm_fault;i++){
   const PMCell *cell=&pm_cells[i];
   int used[PM_MAX_NEIGHBORS]={0};
   for(n=0;n<cell->nn;n++,k++){
    if(k>=ge){pm_die("Fluid topology changed: missing adjacency.");break;}
    v=ae+k*PM_EW;
    if(v[0]!=cell->zone||v[1]!=cell->x||v[2]!=cell->y||v[6]!=cell->z){
     pm_die("Fluid topology changed: adjacency owner differs.");break;
    }
    idx=pm_find_leaf_cell(1,(int)v[3],v[4],v[5],v[7]);
    for(s=0;s<cell->nn;s++)if(!used[s]&&pm_neighbors[cell->off+s]==idx)break;
    if(s==cell->nn){pm_die("Fluid topology changed: owner neighbor differs.");break;}
    used[s]=1;
   }
  }
  if(k!=ge&&!pm_fault)pm_die("Fluid topology changed: unexpected adjacency.");
  if(!pm_fault){
   memcpy(pm_saved_edges,ae,(size_t)ge*PM_EW*sizeof(real));
   if(pm_rank()==0)Message("[PM GRAPH AUDIT] Equivalent owner connectivity at step %lld\n",(long long)N_TIME);
  }
 }
 k=0;
 for(i=0;i<gf;i++){
  v=af+i*PM_FW;if(v[6]!=0.0)continue;
  pair=pm_selected((int)v[0],&solid);wallcounts[pair]++;
  ci=pm_find(1,(int)v[3],v[4],v[5],v[11]);match=0;best=-1;
  for(j=0;j<gf;j++){
   real *b=af+j*PM_FW;if(b[0]!=pm_shadow_ids[pair]||b[6]!=1.0)continue;
   dx=v[1]-b[1];dy=v[2]-b[2];dz=v[10]-b[10];
   if(dx*dx+dy*dy+dz*dz<=PM_GEOM_TOL*PM_GEOM_TOL&&fabs(v[7]-b[7])<=1.0e-7*v[7]&&v[8]*b[8]+v[9]*b[9]+v[12]*b[12]<-0.999999){match++;best=j;}
  }
  if(match!=1||ci<0||k>=pm_nf){pm_die("Wall/shadow requires a unique cross-rank conformal match.");continue;}
  si=pm_find(0,(int)af[best*PM_FW+3],af[best*PM_FW+4],af[best*PM_FW+5],af[best*PM_FW+11]);
  if(si<0){pm_die("Shadow solid owner key missing.");continue;}
  if(build){
   PMFace *w=&pm_faces[k];PMCell *p=&pm_cells[ci],*sp=&pm_cells[si];
   w->wall=(int)v[0];w->shadow=pm_shadow_ids[pair];w->ci=ci;w->si=si;
   p->heat_required=1;sp->heat_required=1;
   w->x=v[1];w->y=v[2];w->z=v[10];w->A=v[7];w->nx=v[8];w->ny=v[9];w->nz=v[12];
   w->wall_mid_x=v[13];w->wall_mid_r=v[14];w->wall_half_length=v[15];
   dx=p->x-w->x;dy=p->y-w->y;dz=p->z-w->z;dist=sqrt(dx*dx+dy*dy+dz*dz);w->df=fabs(dx*w->nx+dy*w->ny+dz*w->nz);
   if(dist<=0.0||w->df<PM_MIN_NORMAL_DISTANCE_RATIO*dist)pm_die("Skew fluid wall cell: normal heat path invalid.");
   dx=sp->x-w->x;dy=sp->y-w->y;dz=sp->z-w->z;dist=sqrt(dx*dx+dy*dy+dz*dz);w->ds=fabs(dx*w->nx+dy*w->ny+dz*w->nz);
   if(dist<=0.0||w->ds<PM_MIN_NORMAL_DISTANCE_RATIO*dist)pm_die("Skew solid wall cell: normal heat path invalid.");
   w->h=p->V/w->A;w->next=p->first;p->first=k;p->area+=w->A;
   for(s=20;s<PM_UDM_COUNT;s++)w->hist[s]=v[PM_FHDR+s-20];
  }else{
   PMFace *w=&pm_faces[k];
   if(w->wall!=(int)v[0]||w->ci!=ci||w->si!=si||w->x!=v[1]||w->y!=v[2]||w->z!=v[10]||w->A!=v[7]||w->nx!=v[8]||w->ny!=v[9]||w->nz!=v[12]||w->wall_mid_x!=v[13]||w->wall_mid_r!=v[14]||w->wall_half_length!=v[15])pm_die("Fixed wall geometry changed.");
   for(s=20;s<PM_UDM_COUNT;s++)if(w->hist[s]!=v[PM_FHDR+s-20])pm_die("Owner face history changed outside this UDF; reload then resume.");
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
  /* heat_required is set on both sides of every paired face. A cell
   * touching several faces appears once, in the original summation order. */
  pm_heat_count=0;
  for(i=0;i<pm_nt;i++)if(pm_cells[i].heat_required)
   pm_heat_ids[pm_heat_count++]=i;
  for(i=0;i<pm_nlc;i++){
   pm_lc[i].gi=pm_index(pm_lc[i].c,pm_lc[i].t);
   if(pm_lc[i].gi<0)pm_die("Local owned cell is absent from global geometry.");
  }
  for(i=0;i<pm_nlf;i++){
   PMLocalFace *l=&pm_lf[i];F_CENTROID(x,l->f,l->t);match=0;l->gi=-1;
   for(j=0;j<pm_nf;j++){
    PMFace *w=&pm_faces[j];dx=x[0]-w->x;dy=x[1]-w->y;dz=PM_Z(x)-w->z;
    if(THREAD_ID(l->t)==(l->solid?w->shadow:w->wall)&&dx*dx+dy*dy+dz*dz<=PM_GEOM_TOL*PM_GEOM_TOL){l->gi=j;match++;}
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
{
 ls_cache_hits=ls_cache_misses=0;
 memset(&pm_perf,0,sizeof(pm_perf));
 pmw_adjust_s=pmw_commit_s=pmw_cleanup_s=pmw_cleanup_nested_s=0.0;
 pmw_adjust_n=pmw_commit_n=0;pmw_last_report_step=-1;
}
static void pm_wall_profile_collective(void)
{
 static const char *name[]={"fields","physics","heat_pair","publish","end_checks_commit",
  "cleanup_exclusive","callback_other","callback_total","adjust_total","end_total",
  "cleanup_enclosing","cleanup_nested"};
 double cleanup=pmw_cleanup_s-pmw_cleanup_nested_s;
 double total=pmw_adjust_s+pmw_commit_s;
 double accounted=pm_perf.fields+pm_perf.physics+pm_perf.pair+pm_perf.publish+pm_perf.commit+cleanup;
 double values[12];
 int i,nr=pm_ranks();
 if(pm_rank()==0)Message("[LEE-B24] topology_hits=%lld topology_rebuilds=%lld paired_cells=%d diagnostics=accepted\n",
                         ls_cache_hits,ls_cache_misses,pm_heat_count);
 values[0]=pm_perf.fields;values[1]=pm_perf.physics;values[2]=pm_perf.pair;
 values[3]=pm_perf.publish;values[4]=pm_perf.commit;values[5]=cleanup;
 values[6]=total-accounted;values[7]=total;
 values[8]=pmw_adjust_s;values[9]=pmw_commit_s;
 values[10]=pmw_cleanup_s;values[11]=pmw_cleanup_nested_s;
 if(pm_rank()==0)Message("[PM-PROFILE-WALL] version=1 clock=monotonic seconds; callback_total includes Adjust and End, pressure-sync, gates and cleanup; fields includes communication; source callbacks, other UDFs and Fluent work outside these callbacks are excluded. Sum first seven categories within one rank; per-category maxima are not additive.\n");
 for(i=0;i<12;i++){
  real local=(real)values[i],lo=local,hi=local,sum=local;
#if RP_NODE
  lo=PRF_GRLOW1(local);hi=PRF_GRHIGH1(local);sum=PRF_GRSUM1(local);
#endif
  if(pm_rank()==0)Message("[PM-PROFILE-WALL] category=%s rank0=%.9g min=%.9g mean=%.9g max=%.9g ranks=%d\n",
   name[i],values[i],(double)lo,(double)sum/(double)nr,(double)hi,nr);
 }
 if(pm_rank()==0)Message("[PM-PROFILE-WALL] adjust_calls=%lld end_calls=%lld time=%.12g step=%lld\n",
  pmw_adjust_n,pmw_commit_n,(double)CURRENT_TIME,(long long)N_TIME);
}
static void pm_fast_profile_print(void)
{
 pm_wall_profile_collective();
 if(pm_rank()!=0)return;
 Message("[PM-FAST FINAL] rank0 monotonic wall seconds: fields=%.6g physics=%.6g pair=%.6g publish=%.6g end_checks_commit=%.6g.\n",
  pm_perf.fields,pm_perf.physics,pm_perf.pair,pm_perf.publish,pm_perf.commit);
 Message("[PM-FAST FINAL] collect calls fast=%.0f full/audit=%.0f; compact global replica=%.6g MB/call; tsat owner eval=%.0f exact-pressure cache-hit=%.0f psat-in-tsat=%.0f (rank0 counters). Normal steps: physics EACH Adjust; consumed first predictor: regular heat refresh only.\n",
  pm_perf.fast_calls,pm_perf.full_calls,(double)pm_fast_total*sizeof(real)/1.0e6,
  pm_perf.tsat_calls,pm_perf.tsat_hits,pm_perf.psat_calls);
 Message("[PM-CACHE 20261024] rank0 exact-input properties: rho eval=%.0f hit=%.0f Ri eval=%.0f hit=%.0f; geometry-ready=%d builds-since-reset=%.0f; edge-cache=%.6g MB/rank. Switches properties=%d geometry=%d. Counters are NOT wall timers.\n",
  pm_perf.rho_evals,pm_perf.rho_hits,pm_perf.ri_evals,pm_perf.ri_hits,
  pm_geometry_cache_valid,pm_perf.geometry_builds,pm_edge_geometry?(double)pm_ne*sizeof(*pm_edge_geometry)/1.0e6:0.0,
  PM_CACHE_PROPERTIES,PM_CACHE_GEOMETRY);
 Message("[PM-FAST ALPHA] exact_geometry_cache=%d hits=%.0f misses=%.0f (rank0 calls since profile reset). Temperature gradients retain their original evaluation policy.\n",
  PM_CACHE_ALPHA_GEOMETRY,pm_perf.alpha_geometry_hits,pm_perf.alpha_geometry_misses);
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
  l->x=x[0];l->y=x[1];l->z=PM_Z(x);l->ax=a[0];l->ay=a[1];l->az=PM_Z(a);
  l->A=sqrt(a[0]*a[0]+a[1]*a[1]+PM_Z(a)*PM_Z(a));
  l->c0=F_C0(l->f,l->t);l->t0=THREAD_T0(l->t);
 }
done:
 free(keys);free(gkeys);free(seen);return !pm_fault;
}
static int pm_fast_fluid_ok(const PMCell *p,const real *v)
{
 int j,ok=1;
 for(j=0;j<9;j++)if(!pm_finite(v[j]))ok=0;
 if(v[7]<=0.0||v[1]<-1.0e-7||v[1]>1.0000001||v[0]<273.16||v[0]>647.096||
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
 /* Mode1 explicitly fixes Tsat. Mode0 reuses ONLY exactly equal pressure;
  * no pressure tolerance, interpolation table or changed-pressure lag. */
 if(pressure==p->p&&pm_finite(p->Ts)&&p->Ts>0.0){
  pm_perf.tsat_hits+=1.0;return p->Ts;
 }
 return pm_tsat(pressure);
}
static int pm_collect_fast_fields(Domain *d,int sparse)
{
 int i=0,k=0,s,r,pos=0,n,rank=pm_rank(),nr=pm_ranks();
 int count[nr],offset[nr],scratch[nr],total;
 Thread *t,*tl,*tv;cell_t c;face_t f;real x[ND_ND],a[ND_ND],*v;
 if(!d||!Data_Valid_P()||N_UDM<PM_UDM_COUNT||nr!=pm_fast_nr||
    !pm_fast_local||!pm_fast_global)pm_die("FAST plan not prepared or process count changed.");
 if(!pm_gate("FAST precondition"))return 0;
 /* Check CURRENT thread iteration order before dereferencing a cached
  * Thread pointer. No cell-face walk, triangulation, sort or allocation.
  * Full topology audit remains available and periodic by default. */
 thread_loop_c(t,d){
  if(PARENT_CELL_THREAD_P(t))continue;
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
   if(x[0]!=p->x||x[1]!=p->y||PM_Z(x)!=p->z||C_VOLUME(c,t)!=p->V){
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
    pm_fast_fluid_ok(p,v);
    /* Owners still validate all current fields. Pure non-wall cells need
     * only T, alpha and pressure on the other partitions. */
    if(sparse&&!p->heat_required&&(v[1]<=PM_ALPHA_MIN||v[1]>=PM_ALPHA_MAX)){
     v[2]=v[7];pos+=3;
    }else pos+=9;
   }else{
    v[1]=C_K_L(c,t);
    if(!pm_finite(v[0])||!pm_finite(v[1])||v[1]<=0.0)
     pm_die("FAST invalid solid field.");
    pos+=2;
   }
  }end_c_loop_int(c,t)
 }
 if(i!=pm_nlc||pos>pm_fast_sizes[rank]||(!sparse&&pos!=pm_fast_sizes[rank]))pm_die("FAST cell/field packet count mismatch.");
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
   if(!pm_has_udm(t)||x[0]!=l->x||x[1]!=l->y||PM_Z(x)!=l->z||
      a[0]!=l->ax||a[1]!=l->ay||PM_Z(a)!=l->az||F_C0(f,t)!=l->c0||THREAD_T0(t)!=l->t0||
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
 if(sparse){
  memset(count,0,sizeof(count));
  count[rank]=pos;
#if RP_NODE
  PRF_GISUM(count,nr,scratch);
#endif
  total=0;
  for(r=0;r<nr;r++){offset[r]=total;total+=count[r];}
 }else{
  memcpy(count,pm_fast_sizes,sizeof(count));
  memcpy(offset,pm_fast_offsets,sizeof(offset));
  total=pm_fast_total;
 }
#if RP_NODE
 if(rank==0){
  if(count[0])memcpy(pm_fast_global,pm_fast_local,(size_t)count[0]*sizeof(real));
  for(r=1;r<nr;r++)if(count[r])
   PRF_CRECV_REAL(r,pm_fast_global+offset[r],count[r],5670);
 }else if(count[rank])
  PRF_CSEND_REAL(0,pm_fast_local,count[rank],5670);
#if PM_FAST_TREE_BCAST
 for(n=1;n<nr;n*=2){
  if(rank<n&&rank+n<nr)PRF_CSEND_REAL(rank+n,pm_fast_global,total,5671);
  else if(rank>=n&&rank<2*n)PRF_CRECV_REAL(rank-n,pm_fast_global,total,5671);
 }
#else
 if(rank==0){
  for(r=1;r<nr;r++)PRF_CSEND_REAL(r,pm_fast_global,total,5671);
 }else PRF_CRECV_REAL(0,pm_fast_global,total,5671);
#endif
#else
 memcpy(pm_fast_global,pm_fast_local,(size_t)total*sizeof(real));
#endif
 pos=0;
 for(i=0;i<pm_nt;i++){
  PMCell *p=&pm_cells[pm_fast_order[i]];v=pm_fast_global+pos;
  p->T=v[0];
  if(p->fluid){
   if(sparse&&!p->heat_required&&(v[1]<=PM_ALPHA_MIN||v[1]>=PM_ALPHA_MAX)){
    p->av=pm_clip(v[1],0.0,1.0);p->p=v[2];p->Ts=PM_TSAT_CONST;pos+=3;
    continue;
   }
   if(!pm_fast_fluid_ok(p,v)){pos+=9;continue;}
   p->av=pm_clip(v[1],0.0,1.0);p->rl=v[2];p->rv=v[3];p->kl=v[4];
   p->kv=v[5];p->mu=v[6];p->p=v[7];p->Ts=v[8];pos+=9;
  }else{
   p->kl=v[1];pos+=2;
   if(!pm_finite(p->T)||!pm_finite(p->kl)||p->kl<=0.0)pm_die("FAST invalid received solid field.");
  }
 }
 if(pos!=total)pm_die("FAST received dynamic packet length mismatch.");
 if(sparse&&N_TIME>0&&N_TIME%100==0&&pm_rank()==0)
  Message("[PM SPARSE] step=%lld packet_bytes=%lld full_bytes=%lld\n",
    (long long)N_TIME,(long long)total*sizeof(real),(long long)pm_fast_total*sizeof(real));
 pm_perf.fast_calls+=1.0;
 return pm_gate("FAST received fields");
}
static int pm_collect_fast(Domain *d)
{return pm_collect_fast_fields(d,0);}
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
static int pm_collect_iteration(Domain *d)
{
#if PM_FAST_FIELDS && PM_TSAT_MODE == 1
 int ok;double started;
#if PM_FAST_AUDIT_EVERY_STEPS > 0
 if(N_TIME%PM_FAST_AUDIT_EVERY_STEPS==0&&pm_fast_audit_step!=N_TIME)
  return pm_collect(d,0);
#endif
 started=pm_fast_clock();
 ok=pm_collect_fast_fields(d,PM_MACRO_CLOSURE==0);
 pm_perf.fields+=pm_fast_clock()-started;
 return ok;
#else
 return pm_collect(d,0);
#endif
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
 /* Root-only baseline oracle: exact old 80-step bisection. This is an
  * explicit diagnostic, NOT part of routine per-iteration work. */
 if(pm_rank()==0)for(j=0;j<pm_nc;j++){
  double reference=PM_TSAT_MODE==1?PM_TSAT_CONST:pm_tsat_reference80(pm_cells[j].p);
  tsdiff=pm_max(tsdiff,fabs(reference-pm_cells[j].Ts));
  if(reference<=0.0||fabs(reference-pm_cells[j].Ts)>1.0e-12)
   pm_die("FAST Tsat differs from original 80-step solver by >1e-12 K.");
 }
 if(!pm_gate("FAST verify transport / saturation reference"))goto done;
 if(pm_rank()==0)Message("[PM-FAST VERIFY] PASS: frozen owner fields fast/full max difference=%.17g; original-80 Tsat max difference=%.17g K. No film history committed or source cache republished. This is NOT a Fluent time-marching validation.\n",maxdiff,tsdiff);
done:
 free(before);free(after);
}

static void pm_publish(int publish_history,int publish_cell_diagnostics)
{
 int i,s;for(i=0;i<pm_nlc;i++){
  PMLocalCell *l=&pm_lc[i];PMCell *p=&pm_cells[l->gi];
  if(publish_cell_diagnostics)
   for(s=PC_GAX;s<PM_UDM_COUNT;s++)C_UDMI(l->c,l->t,s)=p->udm[s];
  C_UDMI(l->c,l->t,PC_INDEX)=l->gi+1;
 }
 if(publish_history)for(i=0;i<pm_nlf;i++)if(!pm_lf[i].solid){
  PMLocalFace *l=&pm_lf[i];for(s=20;s<PM_UDM_COUNT;s++)F_UDMI(l->f,l->t,s)=pm_faces[l->gi].hist[s];
 }
}
static void pm_pair_energy(void)
{
 int i;double balance=0.0,absq=0.0;
 /* The REFERENCE source is paired exactly. Only the regular heat path is
  * locally implicit; film heat and film mass share the unchanged cache.
  * No source callback initiates an MPI collective or depletes film. */
 for(i=0;i<pm_heat_count;i++){
  PMCell *p=&pm_cells[pm_heat_ids[i]];
  p->energy=p->energy_diag=0.0;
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
 for(i=0;i<pm_heat_count;i++){
  PMCell *p=&pm_cells[pm_heat_ids[i]];
  if(!pm_finite(p->energy)||!pm_finite(p->energy_diag)||p->energy_diag<0.0){pm_die("Nonfinite semi-implicit cell heat.");return;}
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
  p->udm[46]=p->energy;p->udm[47]=p->energy_diag;p->udm[48]=p->energy_Tref;
  p->udm[49]=source;p->udm[50]=change;
  net+=source*p->V;through+=fabs(source)*p->V;
  if(p->heat_required)largest=pm_max(largest,fabs(change));
 }
 pm_heat_net_W=net*PM_INTEGRAL_FACTOR;
 pm_heat_throughput_W=0.5*through*PM_INTEGRAL_FACTOR;
 pm_heat_max_dT=largest;
 tol=PM_HEAT_BALANCE_ABS_TOL+PM_HEAT_BALANCE_REL_TOL*pm_heat_throughput_W;
 if(!pm_finite(pm_heat_net_W)||!pm_finite(tol)||fabs(pm_heat_net_W)>tol){
  if(pm_rank()==0)Message("[PM-P FINAL HEAT] UNCONVERGED coupling: net=%.12g " PM_HEAT_UNIT " throughput=%.12g " PM_HEAT_UNIT " allowed=%.12g " PM_HEAT_UNIT " max|Tfinal-Tref|=%.12g K. Increase inner convergence / reduce dt; film history NOT committed.\n",
   pm_heat_net_W,pm_heat_throughput_W,tol,largest);
  pm_die("End-step semi-implicit wall heat is not converged; see FINAL HEAT. Reload valid data before retry.");
 }
}
static int pm_amr_interpolating=0,pm_amr_source_queries=0;
/* Test-only import bridge for an already accepted, fixed-mesh CFF.
 * The controller independently checks wall signature/epoch, model hash,
 * macro values against SV_MASS_TRANSFER and original UDM20 permutation.
 * Silence is not success. All non-zero owner entries must be requested. */
typedef struct {
 int armed,once,done,n,expected,queries,hits,misses,owned,nonzero;
 long long step,iter;
 double time;
 double *value;
 unsigned char *seen;
} B24Import;
static B24Import b24_imp={0}, b24_film={0};
static int b24_read_ticket(void)
{
 B24Import *b=&b24_imp; FILE *f; int id,k,ok=0,signature; double v,h1,h2,h[2];
 if(b->once||pm_ready||pm_amr_interpolating||PM_HISTORY_SIGNATURE!=27131||
    PM_MACRO_TSAT_PRESSURE!=0||PM_TSAT_MODE!=1||PM_MODEL_KIND!=1||PM_LEE_MODE!=1||N_UDM!=72||pm_cache_valid)return 0;
 b->once=1;
 f=fopen("b24_read_ticket.txt","r"); if(!f)return 0;
 pm_config_hash(h);
 if(fscanf(f,"LEE_DUAL_V1 %d %lf %lf %lld %lld %lf %d %d %d",
   &signature,&h1,&h2,&b->step,&b->iter,&b->time,&b->n,&b->expected,&b24_film.expected)!=9||
   b24_film.expected<0||b24_film.expected>b->n||
   signature!=27131||h1!=h[0]||h2!=h[1]||b->step<=0||b->step>=PM_MAX_EXACT_SAVED_STEP||
   b->iter<=0||!pm_finite(b->time)||b->time<=0.||b->n!=28031||b->n>PM_MAX_CELLS||b->step<112||b->step>224||b->step%16!=0||
   b->expected<1||b->expected>b->n)goto end;
 b->value=(double *)calloc((size_t)b->n+1,sizeof(double));
 b->seen=(unsigned char *)calloc((size_t)b->n+1,1);
 if(!b->value||!b->seen)goto end;
 for(k=0;k<b->expected;k++){
  if(fscanf(f,"%d %lf",&id,&v)!=2||id<1||id>b->n||!pm_finite(v)||
     v==0.||b->value[id]!=0.)goto end;
  b->value[id]=v;
 }
 b24_film.step=b->step; b24_film.iter=b->iter; b24_film.time=b->time; b24_film.n=b->n;
 b=&b24_film;
 b->value=(double *)calloc((size_t)b->n+1,sizeof(double));
 b->seen=(unsigned char *)calloc((size_t)b->n+1,1);
 if(!b->value||!b->seen)goto end;
 for(k=0;k<b->expected;k++){
  if(fscanf(f,"%d %lf",&id,&v)!=2||id<1||id>b->n||!pm_finite(v)||
     v<=0.||b->value[id]!=0.)goto end;
  b->value[id]=v;
 }
 {char extra; if(fscanf(f," %c",&extra)==1)goto end;}
 ok=1;
end:
 fclose(f);
 return ok;
}
static real b24_import_source(cell_t c,Thread *t,int from,int to,int film)
{
 B24Import *b=film?&b24_film:&b24_imp; double id=0.,a=0.,tm=0.; int i;
 b->queries++;
 if(!b24_imp.armed||b24_imp.done||pm_ready||pm_cache_valid||pm_amr_interpolating||!t||!FLUID_THREAD_P(t)||
    (THREAD_ID(t)!=84&&THREAD_ID(t)!=138)||!pm_dt_equal((double)CURRENT_TIMESTEP,2.5e-7)||
    from!=PM_LIQUID_INDEX||to!=PM_VAPOR_INDEX||!pm_has_udm(t)||
    b->step!=(long long)N_TIME||b->iter!=(long long)N_ITER||
    !pm_clock_equal(b->time,(double)CURRENT_TIME,(double)CURRENT_TIMESTEP))goto miss;
 id=C_UDMI(c,t,PC_INDEX); a=film?C_UDMI(c,t,PC_ML):C_UDMI(c,t,PC_MAC); tm=C_UDMI(c,t,PC_TIME);
 if(!pm_finite(id)||id<1.||id>b->n||!pm_clock_equal(tm,b->time,(double)CURRENT_TIMESTEP))goto miss;
 i=(int)id;
 if(id!=(double)i||a!=b->value[i])goto miss;
 if(film&&(a<0.||C_UDMI(c,t,55)!=a||C_UDMI(c,t,PC_QML)!=a*PM_HFG||
     C_UDMI(c,t,PC_TOTAL)!=C_UDMI(c,t,PC_MAC)+a))goto miss;
 if(pm_owned(c,t)&&!b->seen[i]){
  b->seen[i]=1; b->owned++; if(a!=0.0)b->nonzero++;
 }
 b->hits++;
 return (real)a;
miss:
 if(!b->misses++)Message("[B24-CFF MISS] rank=%d step=%lld/%lld iter=%lld/%lld time=%.17g/%.17g zones=%d phases=%d/%d id=%.17g udm_time=%.17g rate=%.17g film=%d\n",
  pm_rank(),(long long)N_TIME,b->step,(long long)N_ITER,b->iter,(double)CURRENT_TIME,b->time,
  t?THREAD_ID(t):-1,from,to,id,tm,a,film);
 return 0.;
}
static void pm_update(Domain *d)
{
 int i,used=0,view,retime;
 double stamp,when=(double)CURRENT_TIME,dt=(double)CURRENT_TIMESTEP;
 PMCounter step=N_TIME;
 if(b24_imp.armed){b24_imp.armed=0;pm_die("Adjust forbidden during CFF replay.");}
 if(!pm_gate("previous callback status"))return;
 if(!pm_ready)pm_die("Execute matching pmf_tanasawa_axi_start/resume before iteration.");
 if(!pm_gate("Adjust readiness"))return;
 retime=ml_plan_needs_retime(dt);
 /* Fluent may call Adjust at the accepted boundary before taking a step.
  * An existing predictor is reusable only with its original step size. */
 if(pm_accepted_view(when,step,dt)&&(!pm_bridge_pending||retime)){
  if(!pm_collect(d,0)||!pm_gate("preflight owner exchange"))return;
  pm_prepare_resume_bridge(d);
  if(!pm_gate("preflight next-interval predictor"))return;
  pm_pair_energy();
  if(!pm_gate("preflight paired heat"))return;
  if(retime&&pm_rank()==0)
   Message("[PM AUTO RETIME] accepted boundary step=%lld time=%.17g dt=%.17g\n",
    (long long)step,when,dt);
 }else if(retime&&pm_adjust_step!=step&&pm_next_interval(when,step,dt)){
  /* Fluent can advance its clock before the first Adjust. The last
   * commit/rebind still owns the accepted fields and face history here.
   * Replan before loading current-interval fields or assembling sources. */
  ml_plan_exchange(when,(long long)step,dt);
  if(!pm_gate("first-Adjust film retime"))return;
  pm_bridge_pending=pm_bridge_used=pm_bridge_locked=0;
  pm_bridge_base_step=-1;
  pm_bridge_base_time=-1.0;
  pm_cache_valid=0;pm_cache_step=-1;
  if(pm_rank()==0)
   Message("[PM AUTO RETIME] first Adjust step=%lld time=%.17g dt=%.17g\n",
    (long long)step,when,dt);
 }
 /* Only synchronized hooks may decide a global source-freeze policy.
  * Zero-wall and zero-fluid ranks still take every collective. */
 if(pm_bridge_pending){
  view=pm_bridge_view((double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP);
  if(!pm_all_ok(view>0))pm_die("Preflight/first Adjust outside prepared interval; set dt before pmf_tanasawa_axi_resume. Reload data after a failed step.");
  if(!pm_gate("resume interval identity"))return;
  /* Fluent also invokes Adjust BEFORE time stepping begins (official 3.5).
   * This is not a solved physical interval: leave the predictor pending,
   * do not commit, and do not consume/reset early-source coverage. */
  if(pm_all_ok(view==1)){
   if(!pm_preflight_notice&&pm_rank()==0)
    Message("[PM FINAL] PREFLIGHT_ADJUST time=%.17g step=%lld; predictor stays pending for %.17g/%lld. No history advanced.\n",
     (double)CURRENT_TIME,(long long)N_TIME,pm_cache_time,(long long)pm_cache_step);
   pm_preflight_notice=1;return;
  }
  if(!pm_all_ok(view==2))pm_die("Ranks disagree on preflight versus physical first-Adjust clock view.");
  if(!pm_gate("first Adjust rank-clock agreement"))return;
  used=!pm_all_ok(!pm_bridge_used);
  pm_bridge_locked=used;pm_bridge_pending=0;
  if(pm_rank()==0)Message("[PM FINAL] first Adjust: predictor consumed=%d; %s. step=%lld time=%.17g dt=%.17g\n",
   used,used?"freeze phase/film ONLY for this resumed interval":"normal per-Adjust physics",(long long)N_TIME,(double)CURRENT_TIME,pm_cache_dt);
  if(!used){pm_cache_valid=0;pm_cache_step=-1;}
 }
 if(!pm_next_interval((double)CURRENT_TIME,N_TIME,dt))
  pm_die("Adjust clock is not the next interval after the last accepted wall history.");
 if(!pm_gate("Adjust physical interval"))return;
 if(!pm_collect_iteration(d)||!pm_gate("Adjust owner exchange"))return;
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
 /* Source callbacks use the RAM trial state and the stable PC_INDEX
  * published at start/rebind. Flush Fluent diagnostics once in pm_commit. */
}
static void pm_start(Domain *d,int resume)
{
 b24_imp.armed=0;
 if(pm_rank()==0)Message("[PM FINAL] PREPARE_ENTRY build=%s file=%s compiled=%s %s geometry=%d model=%d mode=%s current_time=%.17g step=%lld dt=%.17g iter=%lld\n",
  PM_RELEASE_BUILD,__FILE__,__DATE__,__TIME__,PM_GEOMETRY,PM_MODEL_KIND,resume?"RESUME":"START",(double)CURRENT_TIME,(long long)N_TIME,(double)CURRENT_TIMESTEP,(long long)N_ITER);
 pm_fault=0;pm_fault_text[0]='\0';
 if(!PM_CONFIG_CONFIRMED)pm_die("3D CONFIG NOT CONFIRMED: edit wall/shadow/pit IDs then set PM_CONFIG_CONFIRMED=1.");
 if(!pm_gate("configuration confirmation"))return;
 pm_free_mesh();
 if(!pm_collect(d,1)||!pm_gate("start/resume exchange"))return;
 pm_validate_config();
 if(!pm_gate("planar configuration / seed region"))return;
 pm_prepare_geometry();if(!pm_gate("fixed geometry stencils"))return;
 if(!pm_prepare_property_cache())pm_die("Invalid reference-property cache inputs.");
 if(!pm_gate("reference property preparation"))return;
 pm_ready=1;pm_physics_start(d,resume);
 if(!pm_gate("start/resume physics"))return;
 pm_prepare_resume_bridge(d);
 if(!pm_gate("next-interval predictor"))return;
 pm_pair_energy();if(!pm_gate("start/resume heat"))return;pm_publish(1,0);
 /* Source history (26/27/29) describes the preceding physical step.
  * AMR interpolates these fields. Refresh only the Lee diagnostic view
  * on the new mesh. UDM61 is the recomputed next-step source, UDM62=1
  * indicates this prediction. Neither is a hook input. */
 if(PM_LEE_MODE){
  int il,jj;
  for(il=0;il<pm_nlc;il++){
   PMLocalCell *lc=&pm_lc[il];PMCell *p=&pm_cells[lc->gi];
   if(!p->fluid)continue;
   C_UDMI(lc->c,lc->t,61)=p->macro;
   C_UDMI(lc->c,lc->t,62)=1.0;
   for(jj=64;jj<=71;jj++)C_UDMI(lc->c,lc->t,jj)=p->udm[jj];
  }
 }
 pm_heat_net_W=pm_heat_throughput_W=pm_heat_max_dT=0.0;
 if(pm_rank()==0)Message("[PM FINAL] %s; %s accepted t=%.17g step=%lld; next interval ends t=%.17g step=%lld dt=%.17g. No history advanced.\n",
  PM_RELEASE_BUILD,resume?"RESUMED":"STARTED",(double)CURRENT_TIME,(long long)N_TIME,pm_cache_time,(long long)pm_cache_step,pm_cache_dt);
 if(pm_rank()==0)Message("[PM FINAL] geometry=%d (1=axi,2=planar,3=3D), model=%d, Tsat-mode=%d Tconst=%.9g K; pits=%d. Fixed mesh per segment, 72 GLOBAL UDM. Source-only film.\n",
  PM_GEOMETRY,PM_MODEL_KIND,PM_TSAT_MODE,(double)PM_TSAT_CONST,PM_PIT_COUNT);
}
static int pm_require_cache(const char *caller)
{
 const char *reason=NULL;double dt=(double)CURRENT_TIMESTEP;int boundary=0;
 char detail[256];
 /* Iteration counters are solver bookkeeping, not source-cache epochs.
  * Identity uses the physical interval; a fresh matching Adjust is also
  * mandatory before commit. No silent arbitrary cross-step reuse. */
 if(!pm_ready||!pm_cache_valid)reason="not-prepared: run pmf_tanasawa_axi_resume after reading data";
 else if(!pm_dt_equal(dt,pm_cache_dt))reason="dt-changed: set dt before retime/resume";
 else {
  boundary=pm_bridge_pending&&strcmp(caller,"end")!=0&&
   pm_bridge_view((double)CURRENT_TIME,N_TIME,dt)>0;
  if(!boundary&&pm_cache_step!=N_TIME)reason="physical-step";
  else if(!boundary&&!pm_clock_equal(pm_cache_time,(double)CURRENT_TIME,dt))reason="physical-time";
 }
 if(reason){
  snprintf(detail,sizeof(detail),"%s %s reader=%s; iter=%lld/%lld step=%lld/%lld t=%.17g/%.17g dt=%.9g/%.9g",
   PM_RELEASE_BUILD,reason,caller,(long long)pm_cache_iter,(long long)N_ITER,(long long)pm_cache_step,(long long)N_TIME,
   pm_cache_time,(double)CURRENT_TIME,pm_cache_dt,dt);
  if(!pm_fault)Message("[PM-RFIX-CACHE rank=%d] %s\n",pm_rank(),detail);
  pm_die(detail);return 0;
 }
 if(pm_bridge_pending&&strcmp(caller,"end")!=0)pm_bridge_used=1;
 return 1;
}
/* Fluent can query source terms while interpolating a new mesh.
 * The journal brackets adaption at one accepted clock. Never dereference
 * the old cell map during these interpolation-only calls. */
/* AMR flag declared above for the read-only restart guard. */
static PMCounter pm_amr_step=-1;
static double pm_amr_time=-1.0;
static int pm_amr_paused_sources(void)
{
 if(!pm_amr_interpolating)return 0;
 if(pm_amr_step!=(PMCounter)N_TIME||
    !pm_clock_equal(pm_amr_time,(double)CURRENT_TIME,(double)CURRENT_TIMESTEP))
  pm_die("AMR did not finish rebuilding before the next physical step.");
 pm_amr_source_queries++;
 return 1;
}
static real pm_transfer(cell_t c,Thread *t,int from,int to,real *lf,real *lt)
{
 int i;if(lf)*lf=0.0;if(lt)*lt=0.0;
 if(!t||PARENT_CELL_THREAD_P(t)||!Data_Valid_P())return 0.0;
 if(b24_imp.armed)return b24_import_source(c,t,from,to,0);
 if(!pm_require_cache("mass"))return 0.0;
 if(from!=PM_LIQUID_INDEX||to!=PM_VAPOR_INDEX){pm_die("Require exactly one liquid0 to vapor1 mechanism.");return 0.0;}
 i=pm_index(c,t);if(i<0||i>=pm_nc){pm_die("Unmapped transfer cell.");return 0.0;}
 if(pm_owned(c,t))pm_cells[i].transfer_seen=1;
 if(NNULLP(THREAD_STORAGE(t,SV_MT_DS_DP)))C_STORAGE_R(c,t,SV_MT_DS_DP)=0.0;
 return (real)pm_cells[i].macro;
}
static real pm_energy(cell_t c,Thread *t,real *derivative)
{
 int i;double temperature,source;*derivative=0.0;
 if(!t||PARENT_CELL_THREAD_P(t)||!Data_Valid_P())return 0.0;
 if(!pm_require_cache("energy"))return 0.0;
 i=pm_index(c,t);if(i<0){pm_die("Unmapped fluid/solid energy cell.");return 0.0;}
 /* Never read a remote/ghost solution field: only owner-cell sources are
  * assembled locally. Ghost inspection retains the reference value. */
 if(!pm_owned(c,t))return (real)(pm_cells[i].energy-pm_cells[i].udm[PC_ML]*PM_HFG);
 pm_cells[i].heat_seen=1;
 temperature=(double)C_T(c,t);
 /* Frozen opposite-side T, conductance and regular-time fraction. The
  * returned source and its local-temperature derivative are CONSISTENT.
  * Do not update the publication stamp, source cache, mass, or film here. */
 source=pm_cells[i].energy-pm_cells[i].energy_diag*(temperature-pm_cells[i].energy_Tref);
 if(!pm_finite(temperature)||!pm_finite(source)){
  pm_die("Nonfinite temperature/source in FINAL heat callback.");return 0.0;
 }
 *derivative=(real)(-pm_cells[i].energy_diag);
 /* Carry the existing vapor reference enthalpy with the external
  * vapor source. The film latent term below remains in the heat path. */
 if(pm_cells[i].fluid&&pm_cells[i].udm[55]!=0.0){
  Thread *vapor=THREAD_SUB_THREAD(t,PM_VAPOR_INDEX);
  double hv;
  if(!vapor||NULLP(THREAD_STORAGE(vapor,SV_H))){
   pm_die("Fluent vapor enthalpy storage required by film vapor source.");return 0.0;
  }
  hv=C_H(c,vapor);
  if(!pm_finite(hv)){
   pm_die("Nonfinite vapor enthalpy for film vapor source.");return 0.0;
  }
  source+=pm_cells[i].udm[55]*hv;
 }
 return (real)(source-pm_cells[i].udm[PC_ML]*PM_HFG);
}
static void pm_heat_profile(Thread *t,int pos,int solid_side)
{
 face_t f;int s;
 if(pm_selected(THREAD_ID(t),&s)<0||s!=solid_side){pm_die("Zero-heat profile belongs only on configured wall/shadow IDs.");return;}
 begin_f_loop(f,t){F_PROFILE(f,t,pos)=0.0;}end_f_loop(f,t)
}
/* Optional numerical source accounting at an accepted Fluent boundary. */
static int pm_accepted_trace_enabled=1;

static void pm_trace_accepted_sources(void)
{
 int i;
 double evap=0.0,cond=0.0,film=0.0,raw_evap=0.0,raw_cond=0.0;
 double vapor_mass=0.0,min_p=DBL_MAX,joint_rate=0.0,dilatation_rate=0.0;
 const double dt=pm_cache_dt, factor=PM_INTEGRAL_FACTOR;
 if(!pm_accepted_trace_enabled||pm_rank()!=0)return;
 for(i=0;i<pm_nc;i++){
  const PMCell *p=&pm_cells[i];
  const double raw_film=p->udm[PC_ML_RAW];
  const double signed_macro=p->udm[PC_MAC_RAW];
  const double light=pm_min(p->rl,p->rv);
  evap+=pm_max(p->macro,0.0)*p->V;
  cond+=pm_max(-p->macro,0.0)*p->V;
  film+=p->udm[PC_ML]*p->V;
  raw_evap+=p->ih_pos*p->V;
  raw_cond+=p->ih_neg*p->V;
  vapor_mass+=p->av*p->rv*p->V;
  min_p=pm_min(min_p,p->p);
  joint_rate=pm_max(joint_rate,(p->ih_pos+p->ih_neg+raw_film)/light);
  dilatation_rate=pm_max(dilatation_rate,
    fabs(signed_macro*(1.0/p->rv-1.0/p->rl)+raw_film/p->rv));
 }
 Message("[PM-ACCEPTED-SOURCE] step=%lld time_s=%.17g dt_s=%.17g evap=%.17g cond=%.17g film=%.17g raw_evap=%.17g raw_cond=%.17g vapor_mass=%.17g\n",
  (long long)pm_committed_step,pm_last_commit,dt,evap*factor,cond*factor,film*factor,
  raw_evap*factor,raw_cond*factor,vapor_mass*factor);
 Message("[PM-ACCEPTED-DT] step=%lld pabs_min_Pa=%.12g joint_raw_Co=%.12g net_raw_volume_fraction=%.12g source_shadow_0p5_s=%.12g\n",
  (long long)pm_committed_step,min_p,dt*joint_rate,dt*dilatation_rate,
  dilatation_rate>0.0?0.5/dilatation_rate:0.0);
}

static void ls_trace(int init,int commit);
static int pm_commit(void)
{
 int i;double stamp;
 if(!pm_gate("end-step callback status"))return 0;
 /* Fluent may call an end hook again while stopped. Never re-commit or
  * require a newly assembled source for an already accepted boundary. */
 if(pm_ready&&pm_accepted_view((double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP))return 0;
 if(!pm_require_cache("end"))pm_die("Missing accepted step cache.");
 if(!pm_gate("end-step cache"))return 0;
 if(pm_bridge_pending||pm_adjust_step!=N_TIME)
  pm_die("No matching Adjust assembled this interval; check the pmf_tanasawa_axi_update hook.");
 if(!pm_gate("end-step Adjust coverage"))return 0;
 for(i=0;i<pm_nlc;i++){
  PMCell *p=&pm_cells[pm_lc[i].gi];
  if(p->heat_required&&!p->heat_seen)pm_die("Missing ENERGY source callback on selected fluid/solid adjacent cells; hook *_heat on both mixture and copper zones.");
  if(p->ml!=0.0&&!p->film_vap_seen)pm_die("Missing film vapor Mass source on this zone.");
  if(p->fluid&&p->macro!=0.0&&!p->transfer_seen)pm_die("Nonzero phase source was not requested on its owner; check mass-transfer hook.");
 }
 if(!pm_gate("accepted source hook coverage"))return 0;
 if(!pm_collect(Get_Domain(1),0)||!pm_gate("end-step owner exchange"))return 0;
 stamp=pm_fast_clock();
 pm_check_heat_end();if(!pm_gate("end-step semi-implicit heat convergence"))return 0;
 pm_physics_commit();if(!pm_gate("end-step film commit"))return 0;
 pm_committed_step=N_TIME;pm_bridge_locked=0;
 if(PM_LEE_MODE)ls_trace(0,1);
 if(!pm_gate("seed lineage commit"))return 0;
 pm_trace_accepted_sources();
 if(pm_bridge_base_step>=0&&pm_bridge_base_step<LLONG_MAX&&N_TIME==pm_bridge_base_step+1&&pm_rank()==0)
  Message("[PM FINAL] FIRST_INTERVAL_ACCEPTED step=%lld time=%.17g history_time=%.17g; original per-Adjust physics from the NEXT interval.\n",
   (long long)N_TIME,(double)CURRENT_TIME,pm_faces[0].hist[PF_TIME]);
 pm_perf.commit+=pm_fast_clock()-stamp;
 stamp=pm_fast_clock();pm_publish(1,1);pm_perf.publish+=pm_fast_clock()-stamp;
 ml_plan_exchange((double)CURRENT_TIME+pm_cache_dt,(long long)N_TIME+1,pm_cache_dt);
 if(!pm_gate("next film/VOF exchange plan"))return 0;
 return 1;
}
#endif

/* Preserved constitutive laws and film accounting; geometry-aware adapter.
 * Uses exchanged owner data and replica history, never Fluent mesh or PRF.
 * Runtime overrides cell energy with paired (qregular+qfilm) cell heat.
 * FINAL signatures and configuration fingerprints reject incompatible restarts.
 */
#ifndef PM_PHYSICS_H
#define PM_PHYSICS_H
static double pm_scalar(const PMCell *p,int which)
{return which==0?p->av:(which==1?p->T:(which==2?p->nx:(which==3?p->ny:p->nz)));}
static int pm_solve_wls(double A[3][3],double b[3],double g[3])
{
 g[0]=g[1]=g[2]=0.0;
#if PM_DIM == 2
 return pm_solve_gradient(A[0][0],A[0][1],A[1][1],b[0],b[1],&g[0],&g[1]);
#else
 return pm_geo_solve_sym(3,(const double (*)[3])A,b,g,1.0e-10,NULL)==1;
#endif
}
static void pm_prepare_geometry(void)
{
 int i,j,k,l,n;double d[3],d2,w,A[3][3],b[3],g[3];
 pm_geometry_cache_valid=0;
#if PM_CACHE_ALPHA_GEOMETRY
 pm_alpha_geometry_valid=0;
 pm_geometry_alpha=(double*)calloc((size_t)pm_nc,sizeof(*pm_geometry_alpha));
 if(!pm_geometry_alpha){pm_die("Exact alpha geometry snapshot allocation failed.");return;}
#endif
#if PM_CACHE_GEOMETRY
 pm_edge_geometry=(PMEdgeGeometry*)calloc((size_t)(pm_ne?pm_ne:1),sizeof(*pm_edge_geometry));
 if(!pm_edge_geometry){pm_die("Edge-geometry allocation failed.");return;}
 for(i=0;i<pm_nc;i++)for(n=0;n<pm_cells[i].nn;n++){
  PMCell *p=&pm_cells[i],*v=&pm_cells[pm_neighbors[p->off+n]];
  PMEdgeGeometry *e=&pm_edge_geometry[p->off+n];
  e->d[0]=v->x-p->x;e->d[1]=v->y-p->y;e->d[2]=v->z-p->z;
  d2=e->d[0]*e->d[0]+e->d[1]*e->d[1]+e->d[2]*e->d[2];
  if(d2>1.0e-30){e->valid=1;e->w=1.0/d2;}
 }
#endif
 pm_gradient_weights=(double(*)[3])calloc((size_t)(pm_ne?pm_ne:1),sizeof(*pm_gradient_weights));
 if(!pm_gradient_weights){pm_die("Gradient-stencil allocation failed.");return;}
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];memset(A,0,sizeof(A));
  for(n=0;n<p->nn;n++){
   PMCell *v=&pm_cells[pm_neighbors[p->off+n]];
   d[0]=v->x-p->x;d[1]=v->y-p->y;d[2]=v->z-p->z;
   d2=d[0]*d[0]+d[1]*d[1]+d[2]*d[2];if(d2<=1.0e-30)continue;
   w=1.0/d2;
   for(k=0;k<PM_DIM;k++)for(l=0;l<PM_DIM;l++)A[k][l]+=w*d[k]*d[l];
  }
  b[0]=1.0;b[1]=b[2]=0.0;p->gradient_ok=p->nn>=PM_DIM&&pm_solve_wls(A,b,g);
  if(!p->gradient_ok)continue;
  for(n=0;n<p->nn;n++){
   PMCell *v=&pm_cells[pm_neighbors[p->off+n]];j=p->off+n;
   d[0]=v->x-p->x;d[1]=v->y-p->y;d[2]=v->z-p->z;
   d2=d[0]*d[0]+d[1]*d[1]+d[2]*d[2];if(d2<=1.0e-30)continue;
   for(k=0;k<3;k++)b[k]=d[k]/d2;
   if(!pm_solve_wls(A,b,g)){p->gradient_ok=0;break;}
   for(k=0;k<3;k++)pm_gradient_weights[j][k]=g[k];
  }
 }
 /* Exact same fixed-wall corner criterion as R3, evaluated ONCE. */
 for(i=0;i<pm_nf;i++){
  PMFace *p=&pm_faces[i];double limit=4.0*p->h;p->smooth=1;
  for(j=0;j<pm_nf;j++){
   PMFace *v=&pm_faces[j];double dx=v->x-p->x,dy=v->y-p->y,dz=v->z-p->z;
   if(dx*dx+dy*dy+dz*dz<limit*limit&&p->nx*v->nx+p->ny*v->ny+p->nz*v->nz<PM_WALL_NORMAL_COS_MIN){p->smooth=0;break;}
  }
 }
 pm_geometry_cache_valid=1;pm_perf.geometry_builds+=1.0;
}
static int pm_gradient(int i,int which,double g[3])
{
 PMCell *p=&pm_cells[i];int j,k,l,n,count=0;double d[3],d2,ds,w,A[3][3]={{0}},b[3]={0};
 g[0]=g[1]=g[2]=0.0;
 if(which<2){
  if(!p->gradient_ok)return 0;
  for(n=0;n<p->nn;n++){
   j=p->off+n;ds=pm_scalar(&pm_cells[pm_neighbors[j]],which)-pm_scalar(p,which);
   for(k=0;k<PM_DIM;k++)g[k]+=pm_gradient_weights[j][k]*ds;
  }
  return pm_finite(g[0])&&pm_finite(g[1])&&pm_finite(g[2]);
 }
 /* Normals have a CURRENT interface-dependent stencil, so its solve
  * is deliberately not frozen or replaced by precomputed full weights. */
#if PM_CACHE_GEOMETRY
 if(!pm_geometry_cache_valid||!pm_edge_geometry){pm_die("Normal edge geometry not prepared; reload/resume.");return 0;}
#endif
 for(n=0;n<p->nn;n++){
  PMCell *v=&pm_cells[pm_neighbors[p->off+n]];
  if(v->ga<1.0||p->ga<1.0)continue;
#if PM_CACHE_GEOMETRY
  {
   const PMEdgeGeometry *e=&pm_edge_geometry[p->off+n];
   if(!e->valid)continue;
   d[0]=e->d[0];d[1]=e->d[1];d[2]=e->d[2];w=e->w;
  }
#else
  d[0]=v->x-p->x;d[1]=v->y-p->y;d[2]=v->z-p->z;
  d2=d[0]*d[0]+d[1]*d[1]+d[2]*d[2];if(d2<=1.0e-30)continue;
  w=1.0/d2;
#endif
  ds=pm_scalar(v,which)-pm_scalar(p,which);
  for(k=0;k<PM_DIM;k++){
   b[k]+=w*d[k]*ds;
   for(l=0;l<PM_DIM;l++)A[k][l]+=w*d[k]*d[l];
  }count++;
 }
 return count>=PM_DIM&&pm_solve_wls(A,b,g);
}
#if PM_CACHE_ALPHA_GEOMETRY
static int pm_alpha_geometry_matches(void)
{
 int i;
 if(!pm_alpha_geometry_valid)return 0;
 for(i=0;i<pm_nc;i++)
  if(memcmp(&pm_geometry_alpha[i],&pm_cells[i].av,sizeof(pm_cells[i].av))!=0)return 0;
 return 1;
}
#endif
static void pm_geometry_fields(void)
{
 int i,n,j,k,head=0,tail=0,alpha_hit=0;double g[3];
#if PM_CACHE_ALPHA_GEOMETRY
 alpha_hit=pm_alpha_geometry_matches();
 pm_alpha_geometry_valid=0;
#endif
 if(alpha_hit)pm_perf.alpha_geometry_hits+=1.0;
 else pm_perf.alpha_geometry_misses+=1.0;
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  if(!alpha_hit){pm_gradient(i,0,g);p->gx=g[0];p->gy=g[1];p->gz=g[2];}
#if PM_DIAGNOSTIC_T_GRAD || PM_MODEL_KIND == 2
  pm_gradient(i,1,g);p->tx=g[0];p->ty=g[1];p->tz=g[2];
#else
  p->tx=p->ty=p->tz=0.0;
#endif
  if(alpha_hit)continue;
  p->ga=sqrt(p->gx*p->gx+p->gy*p->gy+p->gz*p->gz);
  p->nx=p->ga>1.0?p->gx/p->ga:0.0;p->ny=p->ga>1.0?p->gy/p->ga:0.0;p->nz=p->ga>1.0?p->gz/p->ga:0.0;
  p->kappa=0.0;p->connected=0;p->normal_ok=0;memset(p->normal_grad,0,sizeof(p->normal_grad));
  if(p->av>PM_ALPHA_MIN&&pm_seed_cell(p->zone)){p->connected=1;pm_queue[tail++]=i;}
 }
#if PM_CACHE_ALPHA_GEOMETRY
 if(alpha_hit){pm_alpha_geometry_valid=1;return;}
#endif
 /* Union BFS: supports separate bubbles, multiple seeds, coalescence and
  * splitting without persistent bubble labels or spherical matching. */
 while(head<tail){
  i=pm_queue[head++];
  for(n=0;n<pm_cells[i].nn;n++){
   j=pm_neighbors[pm_cells[i].off+n];
   if(!pm_cells[j].connected&&pm_cells[j].av>PM_ALPHA_MIN){pm_cells[j].connected=1;pm_queue[tail++]=j;}
  }
 }
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];p->normal_ok=1;
  for(k=0;k<PM_DIM;k++){
   if(!pm_gradient(i,2+k,g))p->normal_ok=0;
   for(j=0;j<PM_DIM;j++)p->normal_grad[k][j]=g[j];
  }
  if(p->normal_ok)for(k=0;k<PM_DIM;k++)p->kappa+=p->normal_grad[k][k];
 }
#if PM_CACHE_ALPHA_GEOMETRY
 if(!pm_fault){
  for(i=0;i<pm_nc;i++)memcpy(&pm_geometry_alpha[i],&pm_cells[i].av,sizeof(pm_cells[i].av));
  pm_alpha_geometry_valid=1;
 }
#endif
}
static void pm_store_geometry_diagnostics(PMCell *p)
{
 p->udm[PC_GAX]=p->gx;p->udm[PC_GAY]=p->gy;
 p->udm[PC_GTX]=p->tx;p->udm[PC_GTY]=p->ty;p->udm[PC_GA]=p->ga;
 p->udm[51]=p->gz;p->udm[52]=p->tz;p->udm[53]=p->normal_ok;
 p->udm[PC_CONNECTED]=p->connected;p->udm[PC_KAPPA]=p->kappa;
}

static int pm_smooth_wall(const PMFace *w){return w->smooth;}
static double pm_matching_radius(const PMCell *p,const PMFace *w)
{
 double curvature=p->kappa;
#if PM_DIM == 3
 const double n[3]={p->nx,p->ny,p->nz},section_direction[3]={w->nx,w->ny,w->nz};
 /* Normal curvature in the wall-normal/interface-normal section.
  * DO NOT use 1/|div(n)| in 3D (sphere would give R/2). */
 if(!p->normal_ok||pm_geo_directional_curvature(n,p->normal_grad,section_direction,&curvature)!=PM_GEO_OK)return -1.0;
#else
 (void)w;
#endif
 return fabs(curvature)>1.0e-8?1.0/fabs(curvature):-1.0;
}
static double ml_birth_candidate(PMFace *w,double dt,double when)
{
 PMCell *p=&pm_cells[w->ci];double prev,gt,nproj,U,Rm,Ca,delta,theta;
 w->reject=1;
 if(!PM_FILM_ENABLED||w->trial>PM_DRY_DELTA||
    w->hist[PF_STATE]!=PS_WET) return 0.0;
 prev=w->hist[PF_ALPHA];
 if(prev>=PM_SWEEP_ALPHA_V||p->av<PM_SWEEP_ALPHA_V||p->av-prev<PM_MIN_SWEEP_ALPHA_CHANGE) return 0.0;
 if(!p->connected) {w->reject=2;return 0.0;}
 nproj=p->gx*w->nx+p->gy*w->ny+p->gz*w->nz;
 gt=sqrt(pm_max(0.0,p->ga*p->ga-nproj*nproj));
 if(gt<PM_MIN_TANGENT_GRAD) {w->reject=3;return 0.0;}
 U=(p->av-prev)/(dt*gt);Ca=p->mu*U/PM_SIGMA;
 w->speed=U;w->Ca=Ca;
 if(Ca<PM_CA_MIN||Ca>PM_CA_MAX) {w->reject=4;return 0.0;}
 if(!pm_smooth_wall(w)) {w->reject=6;return 0.0;}
 Rm=pm_matching_radius(p,w);
 w->Rm=Rm;
 if(Rm<PM_MIN_CURVATURE_RADIUS_IN_H*pm_max(w->h,p->h)||Rm>PM_MAX_LOCAL_RM) {w->reject=5;return 0.0;}
 delta=pm_ll_delta(Rm,U,p->mu,PM_SIGMA);w->predicted=delta;
 if(!pm_finite(delta)||delta<=PM_DRY_DELTA) {w->reject=7;return 0.0;}
 theta=pm_clip((PM_SWEEP_ALPHA_V-prev)/(p->av-prev),0.0,1.0);
 w->birth_time=when-dt+theta*dt;
 w->reject=0;
 return delta;
}
#define ML_REFERENCE_RHOV pm_reference_rhov
#include "film_reservoir.h"
/* One topology definition for the UDF and AMR. Bulk liquid is attached to
 * the actual pressure outlet and the gas body is the dominant component.
 * Isolated liquid pockets do not generate resolved main-interface patches. */
static int pm_external_topology(int *bulk,int *gas,int *band,int *anchors,int *outer,int *inner)
{
 int i,j,head,tail,best=0;
 double best_volume=0.0;
 *anchors=*outer=*inner=0;
 for(i=0;i<pm_nc;i++)if(pm_cells[i].ih_outlet&&pm_cells[i].av<0.5){
  bulk[i]=1;pm_queue[(*anchors)++]=i;
 }
 for(head=0,tail=*anchors;head<tail;head++){
  const PMCell *cell=&pm_cells[pm_queue[head]];
  for(j=0;j<cell->nn;j++){
   const int neighbor=pm_neighbors[cell->off+j];
   if(!bulk[neighbor]&&pm_cells[neighbor].av<0.5){bulk[neighbor]=1;pm_queue[tail++]=neighbor;}
  }
 }
 for(i=0;i<pm_nc;i++)if(!gas[i]&&pm_cells[i].av>=0.5){
  const int label=i+1;
  double volume=0.0;
  gas[i]=label;pm_queue[0]=i;
  for(head=0,tail=1;head<tail;head++){
   const PMCell *cell=&pm_cells[pm_queue[head]];
   volume+=cell->av*cell->V;
   for(j=0;j<cell->nn;j++){
    const int neighbor=pm_neighbors[cell->off+j];
    if(!gas[neighbor]&&pm_cells[neighbor].av>=0.5){gas[neighbor]=label;pm_queue[tail++]=neighbor;}
   }
  }
  if(volume>best_volume){best_volume=volume;best=label;}
 }
 if(!best)return 0;
 for(i=0;i<pm_nc;i++)if(gas[i]==best){
  const PMCell *cell=&pm_cells[i];
  for(j=0;j<cell->nn;j++){
   const int neighbor=pm_neighbors[cell->off+j];
   if(bulk[neighbor]){band[i]=band[neighbor]=1;(*outer)++;}
   else if(pm_cells[neighbor].av<0.5)(*inner)++;
  }
 }
 return best;
}

/* Fill only a missing vapor probe. Use the distance to a resolved steam
 * cell along the original normal cone; the heat calculation uses that
 * actual distance. No liquid-side relaxation or mixed-cell temperatures. */
static void pm_ih_find_pure_vapor(PMIHPatch *patch,const int *bulk,const int *gas,int body,
                                  int *visit,int stamp,int *depth)
{
 const PMIHPoint mid=pm_ih_interpolate(patch->s.a,patch->s.b,0.5);
 const double h=pm_cells[patch->host].h;
 const double max_distance=pm_max(8.0*h,PM_IH_VAPOR_REACH_M);
 const double box=pm_max(9.0*h,PM_IH_VAPOR_BOX_M);
 double best=DBL_MAX;
 int head,tail=1;
 pm_queue[0]=patch->host;
 visit[patch->host]=stamp;
 depth[patch->host]=0;
 for(head=0;head<tail;head++){
  const int i=pm_queue[head];
  const PMCell *cell=&pm_cells[i];
  const double dx=cell->x-mid.x,dr=cell->y-mid.r;
  const double d=dx*patch->normal.x+dr*patch->normal.r;
  const double t=fabs(dx*patch->normal.r-dr*patch->normal.x);
  const double score=d+2.0*t;
  int j;
  if(gas[i]==body&&cell->av>=1.0-PM_IH_PROBE_PURE&&
     d>1.0e-7*h&&d<=max_distance&&t<=0.75*d&&score<best){
   patch->vap=i;patch->dv=d;best=score;
  }
  if(depth[i]>=PM_IH_VAPOR_HOPS)continue;
  for(j=0;j<cell->nn;j++){
   const int k=pm_neighbors[cell->off+j];
   const PMCell *neighbor=&pm_cells[k];
   if(visit[k]==stamp||(!bulk[k]&&gas[k]!=body)||fabs(neighbor->x-mid.x)>box||
      fabs(neighbor->y-mid.r)>box)continue;
   visit[k]=stamp;depth[k]=depth[i]+1;pm_queue[tail++]=k;
  }
 }
 patch->vap_extended=patch->vap>=0;
}

/* The sample must be inside the proper phase and on the correct normal side
 * of the reconstructed interface. Examine nearby reachable neighbours only.
 * Rank candidates by distance along the normal and by lateral offset. */
static void pm_ih_select_probes(PMIHPatch *patch,const int *bulk,const int *gas,int body,
 int *visit,int stamp,int *depth)
{
 PMIHPoint mid=pm_ih_interpolate(patch->s.a,patch->s.b,0.5);
 const double h=pm_cells[patch->host].h;
 double best_l=DBL_MAX,best_v=DBL_MAX;
 int head,tail=1;
 patch->liq=patch->vap=-1;patch->vap_extended=0;visit[patch->host]=stamp;
 pm_queue[0]=patch->host;depth[patch->host]=0;
 for(head=0;head<tail;head++){
  const int i=pm_queue[head];
  const PMCell *cell=&pm_cells[i];
  const double dx=cell->x-mid.x,dr=cell->y-mid.r;
  const double normal=dx*patch->normal.x+dr*patch->normal.r;
  const double tangent=fabs(dx*patch->normal.r-dr*patch->normal.x);
  const double ax=fabs(normal),score=ax+2.0*tangent;
  int j;
  if(ax>1.0e-7*h&&ax<=8.0*h&&tangent<=0.75*ax){
   if(normal<0.0&&bulk[i]&&cell->av<=PM_IH_PROBE_PURE&&score<best_l){
    patch->liq=i;patch->dl=ax;best_l=score;
   }
   if(normal>0.0&&gas[i]==body&&cell->av>=1.0-PM_IH_PROBE_PURE&&score<best_v){
    patch->vap=i;patch->dv=ax;best_v=score;
   }
  }
  if(depth[i]>=6)continue;
  for(j=0;j<cell->nn;j++){
   const int k=pm_neighbors[cell->off+j];
   const PMCell *neighbor=&pm_cells[k];
   if(visit[k]==stamp||(!bulk[k]&&gas[k]!=body)||fabs(neighbor->x-mid.x)>10*h||
      fabs(neighbor->y-mid.r)>10*h)continue;
   visit[k]=stamp;depth[k]=depth[i]+1;pm_queue[tail++]=k;
  }
 }
 /* The saturation-pressure mode continues using local vapor pressure. */
 if(!PM_MACRO_TSAT_PRESSURE&&patch->liq>=0&&patch->vap<0)
  pm_ih_find_pure_vapor(patch,bulk,gas,body,visit,-stamp,depth);
}

/* Interpolate the same nodal alpha on both sides of each active leaf face.
 * Hanging nodes explicitly enter the coarse neighbour's polygon fan. */
static int pm_ih_member_coordinate(const void *left,const void *right)
{
 const PMIHMember *a=(const PMIHMember*)left,*b=(const PMIHMember*)right;
 if(a->point.x!=b->point.x)return a->point.x<b->point.x?-1:1;
 if(a->point.r!=b->point.r)return a->point.r<b->point.r?-1:1;
 return a->cell-b->cell;
}

static int pm_ih_member_owner(const void *left,const void *right)
{
 const PMIHMember *a=(const PMIHMember*)left,*b=(const PMIHMember*)right;
 if(a->cell!=b->cell)return a->cell-b->cell;
 if(a->angle!=b->angle)return a->angle<b->angle?-1:1;
 return a->node-b->node;
}

static int pm_ih_build_sheet_nodes(void)
{
 int i,j,n,unique=0,node=-1;
 size_t count=(size_t)pm_ne*2;
 for(i=0;i<pm_nc;i++)count+=pm_cells[i].ih_npolygon;
 if(count>(size_t)INT_MAX){pm_die("Interface geometry node index exceeds INT_MAX.");return 0;}
 pm_ih_members=(PMIHMember*)calloc(count,sizeof(*pm_ih_members));
 if(!pm_ih_members){pm_die("Cannot allocate interface geometry nodes.");return 0;}
 n=0;
 for(i=0;i<pm_nc;i++){
  const PMCell *p=&pm_cells[i];
  for(j=0;j<p->ih_npolygon;j++)pm_ih_members[n++]=(PMIHMember){p->ih_polygon[j],0.0,0.0,i,0};
  for(j=0;j<p->nn;j++){
   const PMIHSegment face=pm_ih_edges[p->off+j];
   pm_ih_members[n++]=(PMIHMember){face.a,0.0,0.0,i,0};
   pm_ih_members[n++]=(PMIHMember){face.b,0.0,0.0,i,0};
  }
 }
 if((size_t)n!=count){pm_die("Interface geometry node count does not match leaf topology.");return 0;}
 qsort(pm_ih_members,count,sizeof(*pm_ih_members),pm_ih_member_coordinate);
 for(i=0;i<n;i++){
  const PMIHMember m=pm_ih_members[i];
  if(unique&&pm_ih_member_coordinate(&m,&pm_ih_members[unique-1])==0)continue;
  if(!unique||m.point.x!=pm_ih_members[unique-1].point.x||m.point.r!=pm_ih_members[unique-1].point.r)node++;
  pm_ih_members[unique]=m;pm_ih_members[unique].node=node;unique++;
 }
 pm_ih_nnodes=node+1;pm_ih_nmembers=unique;
 pm_ih_nodes=(PMIHNode*)calloc((size_t)pm_ih_nnodes,sizeof(*pm_ih_nodes));
 if(!pm_ih_nodes){pm_die("Cannot allocate the shared node interpolation field.");return 0;}
 for(i=0;i<unique;i++){
  PMIHMember *m=&pm_ih_members[i];PMIHNode *vertex=&pm_ih_nodes[m->node];
  const PMCell *p=&pm_cells[m->cell];
  const double dx=m->point.x-p->x,dr=m->point.r-p->y,d2=dx*dx+dr*dr;
  if(!(d2>0.0)){pm_die("A leaf node is coincident with its centroid.");return 0;}
  m->angle=atan2(dr,dx);m->weight=1.0/d2;
  vertex->point=m->point;vertex->weight+=m->weight;
 }
 qsort(pm_ih_members,(size_t)unique,sizeof(*pm_ih_members),pm_ih_member_owner);
 for(i=0,j=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  p->ih_node_offset=j;
  while(j<unique&&pm_ih_members[j].cell==i)j++;
  p->ih_node_count=j-p->ih_node_offset;
 }
 return 1;
}

static void pm_ih_read_sheet_alpha(void)
{
 int i;
 for(i=0;i<pm_ih_nnodes;i++)pm_ih_nodes[i].alpha=0.0;
 for(i=0;i<pm_ih_nmembers;i++){
  const PMIHMember *m=&pm_ih_members[i];
  PMIHNode *node=&pm_ih_nodes[m->node];
  node->alpha+=m->weight*(pm_cells[m->cell].av-0.5);
 }
 for(i=0;i<pm_ih_nnodes;i++)pm_ih_nodes[i].alpha/=pm_ih_nodes[i].weight;
}

static int pm_ih_sheet_triangle(int owner,int a,int b,PMIHPatch *out)
{
 const PMCell *p=&pm_cells[owner];
 const PMIHPoint x[3]={{p->x,p->y},pm_ih_nodes[a].point,pm_ih_nodes[b].point};
 const double phi[3]={p->av-0.5,pm_ih_nodes[a].alpha,pm_ih_nodes[b].alpha};
 const int key[3]={pm_ih_nnodes+owner,a,b};
 PMIHPoint section[2];
 int edge[2][2],i,n=0;
 double dx1,dr1,dx2,dr2,gx,gr,angle,dphi1,dphi2,det;
 for(i=0;i<3;i++){
  int l=i,r=(i+1)%3;
  if((phi[l]>=0.0)==(phi[r]>=0.0))continue;
  if(key[l]>key[r]){const int z=l;l=r;r=z;}
  section[n]=pm_ih_interpolate(x[l],x[r],phi[l]/(phi[l]-phi[r]));
  if(phi[l]==0.0)edge[n][0]=edge[n][1]=key[l];
  else if(phi[r]==0.0)edge[n][0]=edge[n][1]=key[r];
  else{edge[n][0]=key[l];edge[n][1]=key[r];}
  n++;
 }
 if(n!=2)return 0;
 out->s=(PMIHSegment){section[0],section[1]};
 if(!(pm_ih_area(out->s)>0.0))return 0;
 dx1=x[1].x-x[0].x;dr1=x[1].r-x[0].r;dx2=x[2].x-x[0].x;dr2=x[2].r-x[0].r;
 dphi1=phi[1]-phi[0];dphi2=phi[2]-phi[0];det=dx1*dr2-dr1*dx2;
 gx=dphi1*dr2-dphi2*dr1;gr=dx1*dphi2-dx2*dphi1;
 angle=hypot(gx,gr);
 if(!(fabs(det)>1e-12*p->h*p->h)||!(angle>0.0))return -1;
 if(det<0.0)angle=-angle;
 out->normal=(PMIHPoint){gx/angle,gr/angle};
 out->host=owner;out->other=-1;out->liq=out->vap=-1;
 memcpy(out->end,edge,sizeof(edge));
 return 1;
}

typedef struct {int a,b,patch;} PMIHJoin;

static int pm_ih_join_compare(const void *left,const void *right)
{
 const PMIHJoin *a=(const PMIHJoin*)left,*b=(const PMIHJoin*)right;
 if(a->a!=b->a)return a->a-b->a;
 if(a->b!=b->b)return a->b-b->b;
 return a->patch-b->patch;
}

static int pm_ih_root(int *parent,int i)
{
 while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}
 return i;
}

static int pm_ih_keep_external_sheet(const int *band)
{
 const int count=pm_ih_patch_count;
 PMIHJoin *join;
 int *parent,*anchored;
 double *areas,best_area=0.0;
 int i,j,n=0,best=-1;
 pm_ih_discarded_area=0.0;
 if(!count)return 1;
 join=(PMIHJoin*)calloc((size_t)2*count,sizeof(*join));
 parent=(int*)calloc((size_t)2*count,sizeof(*parent));
 areas=(double*)calloc((size_t)count,sizeof(*areas));
 if(!join||!parent||!areas){
  free(join);free(parent);free(areas);
  pm_die("Cannot allocate exterior sheet connectivity.");return 0;
 }
 anchored=parent+count;
 for(i=0;i<count;i++){
  const PMIHPatch *p=&pm_ih_patches[i];
  parent[i]=i;
  for(j=0;j<2;j++)join[2*i+j]=(PMIHJoin){p->end[j][0],p->end[j][1],i};
 }
 qsort(join,(size_t)2*count,sizeof(*join),pm_ih_join_compare);
 for(i=1;i<2*count;i++)if(join[i-1].a==join[i].a&&join[i-1].b==join[i].b){
  const int a=pm_ih_root(parent,join[i-1].patch);
  const int b=pm_ih_root(parent,join[i].patch);
  if(a!=b)parent[b]=a;
 }
 for(i=0;i<count;i++){
  const int root=pm_ih_root(parent,i);
  const PMIHPatch *p=&pm_ih_patches[i];
  areas[root]+=pm_ih_area(p->s);
  if(band[p->host]==1)anchored[root]=1;
 }
 for(i=0;i<count;i++)if(anchored[i]&&areas[i]>best_area){best_area=areas[i];best=i;}
 for(i=0;i<count;i++){
  if(pm_ih_root(parent,i)==best)pm_ih_patches[n++]=pm_ih_patches[i];
  else pm_ih_discarded_area+=pm_ih_area(pm_ih_patches[i].s);
 }
 pm_ih_patch_count=n;
 free(join);free(parent);free(areas);
 return 1;
}

/* Where the contour lies on a pure cell boundary, put the source on an
 * immediate donor-side neighbour for the sign absent in the host cell. */
static int pm_ih_other_donor(const PMIHPatch *patch,const int *bulk,const int *gas,int body)
{
 const PMCell *p=&pm_cells[patch->host];
 double best=DBL_MAX;
 int j,other=-1;
 if(p->av>PM_IH_CUT_MIN&&p->av<1.0-PM_IH_CUT_MIN)return -1;
 for(j=0;j<p->nn;j++){
  const int k=pm_neighbors[p->off+j];
  const PMCell *q=&pm_cells[k];
  const PMIHPoint m=pm_ih_interpolate(patch->s.a,patch->s.b,0.5);
  const double dx=q->x-m.x,dr=q->y-m.r,dist=dx*dx+dr*dr;
  const double d=dx*patch->normal.x+dr*patch->normal.r;
  if(!(dist<best))continue;
  if(p->av<=PM_IH_CUT_MIN?(gas[k]==body&&d>0.0):(bulk[k]&&d<0.0)){best=dist;other=k;}
 }
 return other;
}


/* Gather a bounded two-ring phase-sided stencil. Geometry and weights are
 * cached with alpha. Temperatures are pulled anew from accepted owner
 * fields at every evaluation, including on a geometry cache hit. */
static int pm_ih_local_stencil(PMIHPatch *patch,const int *bulk,const int *gas,int body,
                               int *visit,int stamp,int *depth)
{
 const PMIHPoint mid=pm_ih_interpolate(patch->s.a,patch->s.b,0.5);
 const double host_h=pm_cells[patch->host].h;
 int head,tail=1;
 patch->local_offset=pm_ih_local_count;
 patch->local_count=0;
 visit[patch->host]=stamp;depth[patch->host]=0;pm_queue[0]=patch->host;
 for(head=0;head<tail;head++){
  const int i=pm_queue[head];
  const PMCell *q=&pm_cells[i];
  const double dx=q->x-mid.x,dr=q->y-mid.r;
  const double normal=dx*patch->normal.x+dr*patch->normal.r;
  const double tangent=dx*patch->normal.r-dr*patch->normal.x;
  const double dist=fabs(normal);
  const double h=pm_min(host_h,q->h);
  const int side=normal>0.0;
  int j;
  if(dist>=0.15*h&&((side&&gas[i]==body)||(!side&&bulk[i]))){
   const double phase=side?q->av:1.0-q->av;
   const double w=phase*phase/(dist*dist+4.0*tangent*tangent+h*h);
   if(pm_ih_local_count==pm_ih_local_cap){
    const int new_cap=pm_ih_local_cap?2*pm_ih_local_cap:1024;
    PMIHSample *next=(PMIHSample*)realloc(pm_ih_local_samples,(size_t)new_cap*sizeof(*next));
    if(!next){pm_die("Unable to grow the two-ring thermal stencil.");return 0;}
    pm_ih_local_samples=next;pm_ih_local_cap=new_cap;
   }
   pm_ih_local_samples[pm_ih_local_count++]=(PMIHSample){i,side,w*dist,w*dist*dist};
   patch->local_count++;
  }
  if(depth[i]>=2)continue;
  for(j=0;j<q->nn;j++){
   const int k=pm_neighbors[q->off+j];
   if(visit[k]==stamp||(!bulk[k]&&gas[k]!=body))continue;
   visit[k]=stamp;depth[k]=depth[i]+1;pm_queue[tail++]=k;
  }
 }
 return 1;
}

static int pm_ih_reconstruct(void)
{
 int i,j,anchors,outer,inner,body,*bulk,*gas,*band,*visit,*depth;
 if(pm_ih_cache){
  for(i=0;i<pm_nc;i++)if(pm_ih_alpha[i]!=pm_cells[i].av)break;
  if(i==pm_nc)return 1;
 }
 pm_ih_cache=0;
 if(!pm_ih_labels){
  pm_ih_labels=(int*)calloc((size_t)pm_nc*5,sizeof(*pm_ih_labels));
  pm_ih_alpha=(double*)calloc((size_t)pm_nc,sizeof(*pm_ih_alpha));
  if(!pm_ih_labels||!pm_ih_alpha||!pm_ih_build_sheet_nodes()){
   pm_die("Unable to allocate interface heat geometry.");return 0;
  }
 }
 memset(pm_ih_labels,0,(size_t)pm_nc*5*sizeof(*pm_ih_labels));
 bulk=pm_ih_labels;gas=bulk+pm_nc;band=gas+pm_nc;visit=band+pm_nc;depth=visit+pm_nc;
 body=pm_external_topology(bulk,gas,band,&anchors,&outer,&inner);
 if(!anchors){pm_die("Interface heat requires liquid connectivity to the configured pressure outlet.");return 0;}
 pm_ih_patch_count=pm_ih_cut_rejected=pm_ih_local_count=0;pm_ih_discarded_area=0.0;
 if(body&&outer){
  for(i=0;i<pm_nc;i++)if(band[i]==1){
   const PMCell *p=&pm_cells[i];
   for(j=0;j<p->nn;j++){
    const int k=pm_neighbors[p->off+j];
    if(!band[k]&&(bulk[k]||gas[k]==body))band[k]=2;
   }
  }
  pm_ih_read_sheet_alpha();
  for(i=0;i<pm_nc;i++)if(band[i]){
   const PMCell *p=&pm_cells[i];
   const PMIHMember *m=pm_ih_members+p->ih_node_offset;
   for(j=0;j<p->ih_node_count;j++){
    PMIHPatch patch;
    int ok=pm_ih_sheet_triangle(i,m[j].node,m[(j+1)%p->ih_node_count].node,&patch);
    if(ok<0){pm_ih_cut_rejected++;continue;}
    if(!ok)continue;
    if(pm_ih_patch_count==pm_ih_patch_cap){
     const int next=pm_ih_patch_cap?2*pm_ih_patch_cap:1024;
     PMIHPatch *grown=(PMIHPatch*)realloc(pm_ih_patches,(size_t)next*sizeof(*pm_ih_patches));
     if(!grown){pm_die("Cannot expand exterior interface packet.");return 0;}
     pm_ih_patches=grown;pm_ih_patch_cap=next;
    }
    pm_ih_patches[pm_ih_patch_count++]=patch;
   }
  }
  if(!pm_ih_keep_external_sheet(band))return 0;
  for(i=0;i<pm_ih_patch_count;i++){
   PMIHPatch *patch=&pm_ih_patches[i];
   patch->other=pm_ih_other_donor(patch,bulk,gas,body);
   if(pm_macro_variant==PM_CLOSURE_PROBES)
    pm_ih_select_probes(patch,bulk,gas,body,visit,i+1,depth);
   else if(pm_macro_variant!=PM_CLOSURE_LEE&&
           !pm_ih_local_stencil(patch,bulk,gas,body,visit,i+1,depth))return 0;
   else if(pm_macro_variant==PM_CLOSURE_LEE)patch->local_count=0;
  }
 }
 for(i=0;i<pm_nc;i++)pm_ih_alpha[i]=pm_cells[i].av;
 return (pm_ih_cache=1);
}

static void pm_ih_report_probes(void)
{
 int i;
 double total=0.0,near=0.0,extended=0.0,liq_missing=0.0,vap_missing=0.0;
 double vapor_distance=0.0,vapor_max=0.0;
 if(pm_rank()!=0)return;
 for(i=0;i<pm_ih_patch_count;i++){
  const PMIHPatch *p=&pm_ih_patches[i];
  const double area=pm_ih_area(p->s);
  total+=area;
  if(p->liq<0)liq_missing+=area;
  if(p->vap<0)vap_missing+=area;
  if(p->liq<0||p->vap<0)continue;
  if(p->vap_extended)extended+=area;
  else near+=area;
  vapor_distance+=area*p->dv;
  vapor_max=pm_max(vapor_max,p->dv);
 }
 Message("[PM-PROBES] step=%lld time=%.17g total_m2=%.12g near_m2=%.12g extended_m2=%.12g "
         "liquid_missing_m2=%.12g vapor_missing_m2=%.12g vapor_mean_m=%.12g vapor_max_m=%.12g\n",
         (long long)N_TIME,(double)CURRENT_TIME,total*PM_INTEGRAL_FACTOR,
         near*PM_INTEGRAL_FACTOR,extended*PM_INTEGRAL_FACTOR,liq_missing*PM_INTEGRAL_FACTOR,
         vap_missing*PM_INTEGRAL_FACTOR,near+extended>0.0?vapor_distance/(near+extended):0.0,vapor_max);
}

#include "film_interface_overlap.h"
/* With the normal coordinate positive into each phase, the least-squares
 * model is T_i-T_I = d_i*g. G and H below give q''=H-G*(T_I-Tsat).
 * No distant pure vapor cell is required. The liquid-only fallback is
 * explicitly counted and does not manufacture a vapor temperature. */
static int pm_ih_local_heat(const PMIHPatch *patch,double Ts,double K,int kinetic,
                            PMIHHeat *heat,double *Tl,double *Tv,double *pv,
                            double *ql,double *qv,int *has_vapor)
{
 double numerator[2]={0.0,0.0},first[2]={0.0,0.0},second[2]={0.0,0.0};
 double g[2]={0.0,0.0},h[2]={0.0,0.0},pressure=0.0,theta;
 int i,k;
 for(i=0;i<patch->local_count;i++){
  const PMIHSample *a=&pm_ih_local_samples[patch->local_offset+i];
  const PMCell *p=&pm_cells[a->cell];
  const double conductivity=a->side?p->kv:p->kl;
  const double wd=conductivity*a->wd;
  numerator[a->side]+=wd*(p->T-Ts);
  first[a->side]+=wd;
  second[a->side]+=a->wd2;
  if(a->side)pressure+=wd*p->p;
 }
 if(!(second[0]>0.0))return 0;
 for(k=0;k<2;k++)if(second[k]>0.0){
  g[k]=first[k]/second[k];
  h[k]=numerator[k]/second[k];
 }
 *has_vapor=second[1]>0.0;
 *Tl=Ts+numerator[0]/first[0];
 *Tv=*has_vapor?Ts+numerator[1]/first[1]:0.0;
 *pv=*has_vapor?pressure/first[1]:0.0;
 theta=kinetic?(h[0]+h[1])/(g[0]+g[1]+PM_HFG*K):0.0;
 *ql=h[0]-g[0]*theta;
 *qv=h[1]-g[1]*theta;
 heat->TI=Ts+theta;
 heat->heat=kinetic?PM_HFG*K*theta:h[0]+h[1];
 heat->flux=heat->heat/PM_HFG;
 heat->closure_error=*ql+*qv-heat->heat;
 if(!pm_finite(heat->flux)||!pm_finite(heat->TI)||!pm_finite(heat->closure_error))return -1;
 return 1;
}

static double pm_ih_lee_volumetric(const PMCell *p,double Ts)
{
 const double theta=pm_deadband(p->T-Ts,PM_TEMP_DEADBAND);
 const double relax=theta>0.0?PM_LEE_FE*(1.0-p->av)*p->rl:PM_LEE_FC*p->av*p->rv;
 if(!(p->ga>PM_INTERFACE_GRAD_MIN))return 0.0;
 if(p->av<=PM_ALPHA_MIN||p->av>=PM_ALPHA_MAX)return 0.0;
 return relax*(theta/Ts);
}

static PMCell *pm_ih_phase_donor(const PMIHPatch *patch,double flux)
{
 PMCell *p=&pm_cells[patch->host];
 if(patch->other>=0&&((flux<0.0&&p->av<=PM_IH_CUT_MIN)||
                      (flux>0.0&&p->av>=1.0-PM_IH_CUT_MIN)))p=&pm_cells[patch->other];
 return p;
}

static int pm_ih_evaluate_alternate(double dt)
{
 const int lee=pm_macro_variant==PM_CLOSURE_LEE;
 const int kinetic=pm_macro_variant==PM_CLOSURE_LOCAL_TANA;
 const double Ts=PM_TSAT_CONST;
 const double K=kinetic?pm_tanasawa_coefficient(pm_reference_rhov(Ts),PM_HFG,Ts,PM_RV,PM_ACCOMMODATION):0.0;
 int i;
 if(lee){
  for(i=0;i<pm_ih_patch_count;i++){
   const PMIHPatch *s=&pm_ih_patches[i];
   PMCell *p=&pm_cells[s->host];
   p->udm[PC_IH_GEOM]+=pm_ih_area(s->s)/p->V;
  }
 }
 for(i=0;i<pm_ih_patch_count;i++){
  const PMIHPatch *s=&pm_ih_patches[i];
  const double geom=pm_ih_area(s->s);
  const double area=pm_ih_available_area(&pm_cells[s->host],
     s->other>=0?&pm_cells[s->other]:NULL,s->s,s->normal,dt);
  PMCell *p=&pm_cells[s->host];
  double Tl=0.0,Tv=0.0,pv=0.0,ql=0.0,qv=0.0,rate,weight;
  int has_vapor=0;
  PMIHHeat heat;
  if(pm_fault)return 0;
  pm_ih_shadow_area+=geom-area;
  if(lee){
   /* Preserve the legacy volumetric source and fade only the covered
    * fraction of its cell's reconstructed interface. No second A/V. */
   const double area_cell=p->udm[PC_IH_GEOM]*p->V;
   if(area<=0.0||!(area_cell>0.0))continue;
   rate=pm_ih_lee_volumetric(p,Ts)*(area/area_cell);
   heat=(PMIHHeat){p->T,0.0,rate*p->V*PM_HFG/area,0.0};
  }else{
   int status=pm_ih_local_heat(s,Ts,K,kinetic,&heat,&Tl,&Tv,&pv,&ql,&qv,&has_vapor);
   if(status<0){pm_die("Nonfinite two-ring interface heat closure.");return 0;}
   if(status>0)p=pm_ih_phase_donor(s,heat.flux);
   p->udm[PC_IH_GEOM]+=geom/p->V;
   if(area<=0.0)continue;
   if(status==0){
    pm_closure_audit.unresolved+=area;
    continue;
   }
   rate=heat.flux*area/p->V;
   if(!has_vapor)pm_closure_audit.liquid_only+=area;
   pm_closure_audit.gross_liquid_heat+=fabs(ql)*area;
   pm_closure_audit.gross_vapor_heat+=fabs(qv)*area;
  }
  weight=area/p->V;
  p->macro+=rate;
  if(rate>0.0){p->ih_pos+=rate;pm_closure_audit.evap+=rate*p->V;}
  else{p->ih_neg-=rate;pm_closure_audit.cond-=rate*p->V;}
  p->udm[PC_IH_ACTIVE]+=weight;
  p->udm[PC_IH_TI]+=weight*heat.TI;
  p->udm[PC_IH_TL]+=weight*Tl;
  p->udm[PC_IH_TV]+=weight*Tv;
  p->udm[PC_IH_PV]+=weight*pv;
  p->udm[PC_IH_TSAT]+=weight*Ts;
  if(fabs(heat.closure_error)>fabs(p->udm[PC_IH_ERROR]))p->udm[PC_IH_ERROR]=heat.closure_error;
  pm_closure_audit.usable+=area;
  pm_closure_audit.max_heat_error=pm_max(pm_closure_audit.max_heat_error,fabs(heat.closure_error));
  pm_ih_heat_W+=heat.heat*area;
 }
 return 1;
}

static const char *pm_closure_name(void)
{
 switch(pm_macro_variant){
 case PM_CLOSURE_LEE:return PM_LEE_MODE==1?"adaptive_lee":"band_lee_100";
 case PM_CLOSURE_LOCAL_TANA:return "local_tanasawa";
 case PM_CLOSURE_LOCAL_STEFAN:return "local_stefan";
 default:return "probes";
 }
}

static void pm_closure_report(const char *stage)
{
 const PMClosureAudit *a=&pm_closure_audit;
 double applied_e=0.0,applied_c=0.0,geometry=0.0,film=0.0;
 int i;
 if(pm_rank()!=0)return;
 for(i=0;i<pm_nc;i++){
  const PMCell *p=&pm_cells[i];
  geometry+=p->udm[PC_IH_GEOM]*p->V;film+=p->ml*p->V;
  applied_e+=pm_max(p->macro,0.0)*p->V;
  applied_c+=pm_max(-p->macro,0.0)*p->V;
 }
 Message("[PM-CLOSURE] stage=%s mode=%s step=%lld time=%.17g geometry_m2=%.12g usable_m2=%.12g unresolved_m2=%.12g "
         "liquid_only_m2=%.12g film_overlap_m2=%.12g raw_evap_kg_s=%.12g raw_cond_kg_s=%.12g "
         "cell_net_positive_kg_s=%.12g cell_net_negative_kg_s=%.12g film_kg_s=%.12g "
         "gross_liquid_heat_W=%.12g gross_vapor_heat_W=%.12g max_heat_residual_W_m2=%.12g\n",
     stage,pm_closure_name(),(long long)N_TIME,(double)CURRENT_TIME,geometry*PM_INTEGRAL_FACTOR,
     a->usable*PM_INTEGRAL_FACTOR,a->unresolved*PM_INTEGRAL_FACTOR,a->liquid_only*PM_INTEGRAL_FACTOR,
     pm_ih_shadow_area*PM_INTEGRAL_FACTOR,a->evap*PM_INTEGRAL_FACTOR,a->cond*PM_INTEGRAL_FACTOR,
     applied_e*PM_INTEGRAL_FACTOR,applied_c*PM_INTEGRAL_FACTOR,film*PM_INTEGRAL_FACTOR,
     a->gross_liquid_heat*PM_INTEGRAL_FACTOR,a->gross_vapor_heat*PM_INTEGRAL_FACTOR,a->max_heat_error);
}

/* Adaptive Lee for the unweighted, finite VOF band. A/V ~ 1/h (one mesh
 * length of diffuse interface), h=sqrt(meridional area), NOT cbrt(V).
 * Axisymmetric geometric clipping is needed only at an active film. */
static double lee_overlap_free(int i,double dt)
{
 PMCell *p=&pm_cells[i];
 PMIHPoint normal,vertices[PM_IH_MAX_VERTICES+2];
 PMIHSegment line;
 double g[3],dis[PM_IH_MAX_VERTICES],norm,lo=DBL_MAX,hi=-DBL_MAX,area,cut=0.0;
 int n=p->ih_npolygon,j,it,m,crossings;
 if(p->ml<=0.0)return 1.0;
 if(!pm_gradient(i,0,g)||(norm=hypot(g[0],g[1]))<=DBL_MIN){
  /* No direction for a film-overlap test. Flag an unresolved footprint. */
  pm_closure_audit.unresolved+=p->V/p->h;
  return 0.0;
 }
 normal=(PMIHPoint){g[0]/norm,g[1]/norm};
 for(j=0;j<n;j++){
  PMIHPoint a=p->ih_polygon[j];
  dis[j]=(a.x-p->x)*normal.x+(a.r-p->y)*normal.r;
  lo=fmin(lo,dis[j]);hi=fmax(hi,dis[j]);
 }
 /* Clip the convex cell towards vapor. The revolved volume is monotone. */
 for(it=0;it<42;it++){
  cut=(hi+lo)*0.5;m=0;crossings=0;
  for(j=0;j<n;j++){
   int k=(j+1)%n;
   int in_a=(dis[j]>=cut),in_b=(dis[k]>=cut);
   if(in_a)vertices[m++]=p->ih_polygon[j];
   if(in_a!=in_b){
    PMIHPoint q=pm_ih_interpolate(p->ih_polygon[j],p->ih_polygon[k],(cut-dis[j])/(dis[k]-dis[j]));
    if(crossings==0)line.a=q;else line.b=q;
    crossings++;vertices[m++]=q;
   }
  }
  if(crossings!=2||m<3){pm_die("Lee wall footprint clip failed");return 0.0;}
  if(pm_ih_volume(vertices,m)>p->av*p->V)lo=cut;else hi=cut;
 }
 area=pm_ih_area(line);
 if(!(area>0.0)){pm_die("Degenerate Lee film footprint");return 0.0;}
 return pm_clip(pm_ih_available_area(p,NULL,line,normal,dt)/area,0.0,1.0);
}

/* Chen, Nie, Yan (2020), doi:10.1016/j.ijheatmasstransfer.2019.119279.
 * Project extensions: hard VOF gate, shifted 0.05 K dead zone, fixed
 * reverse frequency, and fractional suppression over active films.
 * UDM64..71: 1/h, available/h, Tcell, beta_e, selected, free, Tsat, lineage.
 * No pure-phase sample search, temperature gradient or largest-sheet gate. */
/* Seed lineage uses the accepted >=0.5 region, never the largest gas label
 * and never a new pit seed after startup. Cell UDM71 is mapped by Fluent
 * and carried in the existing all-rank owner exchange on resume/adaption.
 * Only gas connected by shared faces to overlapping previous gas is tagged.
 * A split keeps both resolved descendants. No sub-threshold path is allowed. */
static void ls_trace(int init, int commit)
{
 int i,k,head=0,tail=0,nseed=0,nwet,ngas;
 double best=-1.;int origin=-1;
 /* A trial flood fill depends only on the two Boolean seed/gas masks,
  * fixed adjacency and outlet membership. No tolerance or hash is used.
  * Rebuild on every commit, before publication of the next parent mask. */
 if(!init&&!commit&&ls_cache_valid){
  for(i=0;i<pm_nc;i++){
   const PMCell *p=&pm_cells[i];
   unsigned char key=(unsigned char)((p->av>=0.5)+2*(p->ls_parent>=0.5));
   if(key!=ls_cache_key[i])break;
  }
  if(i==pm_nc){ls_cache_hits++;return;}
 }
 ls_cache_valid=0;
 if(!init&&!commit)ls_cache_misses++;
 if(init){
  for(i=0;i<pm_nc;i++){
   PMCell *p=&pm_cells[i];
   /* Inner point of the single supplied 1 mm deep pit */
   double score=(p->x-0.0095)*(p->x-0.0095)+p->y*p->y;
   if(pm_seed_cell(p->zone)&&p->av>=0.99&&(origin<0||score<best)){origin=i;best=score;}
  }
  if(origin<0){pm_die("Seed core not found on initial patch.");return;}
 }
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  p->ls_bulk=p->ls_gate=p->ls_gas=0;
  ls_cache_key[i]=(unsigned char)((p->av>=0.5)+2*(p->ls_parent>=0.5));
  if(p->av>=0.5&&(init?i==origin:p->ls_parent>=0.5)){
   pm_queue[tail++]=i;p->ls_gas=1;
  }
 }
 nseed=tail;
 while(head<tail){
  PMCell *p=&pm_cells[pm_queue[head++]];
  for(k=0;k<p->nn;k++){
   int j=pm_neighbors[p->off+k];PMCell *q=&pm_cells[j];
   if(!q->ls_gas&&q->av>=0.5){q->ls_gas=1;pm_queue[tail++]=j;}
  }
 }
 ngas=tail;
 head=tail=0;
 for(i=0;i<pm_nc;i++)if(pm_cells[i].ih_outlet&&pm_cells[i].av<0.5){
   pm_cells[i].ls_bulk=1;pm_queue[tail++]=i;
 }
 if(!tail){pm_die("No bulk liquid outlet for exterior interface.");return;}
 while(head<tail){
  int a=pm_queue[head++];
  PMCell *p=&pm_cells[a];
  for(k=0;k<p->nn;k++){
   int j=pm_neighbors[p->off+k];PMCell *q=&pm_cells[j];
   if(q->ls_gas){p->ls_gate=1;q->ls_gate=1;}
   else if(!q->ls_bulk&&q->av<0.5){q->ls_bulk=1;pm_queue[tail++]=j;}
  }
 }
 nwet=tail;
 ls_cache_valid=!init&&!commit;
 if(commit){
  int eligible=0,excluded=0,other=0;
  for(i=0;i<pm_nc;i++){
   PMCell *p=&pm_cells[i];
   p->udm[71]=p->ls_parent=p->ls_gas?1.:0.;
   if(p->av>=0.5&&!p->ls_gas)other++;
   if(p->av>PM_ALPHA_MIN&&p->av<PM_ALPHA_MAX){
    if(p->ls_gate)eligible++;else excluded++;
   }
  }
  if(pm_rank()==0)Message("[LS-TRACK] step=%lld init=%d overlap=%d gas=%d bulk=%d selected=%d skipped=%d foreign=%d\n",(long long)N_TIME,init,nseed,ngas,nwet,eligible,excluded,other);
 }
}


static int lee_mixed_cells(double dt)
{
 int i;
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  double theta,free_frac,al,beta,scale,rate,geom;
  if(p->av<=PM_ALPHA_MIN||p->av>=PM_ALPHA_MAX)continue;
  al=1.0-p->av;
  if(!p->ls_gate)continue; /* Binary exterior gate, no W */
  theta=pm_deadband(p->T-p->Ts,PM_TEMP_DEADBAND);
  free_frac=lee_overlap_free(i,dt);
  if(pm_fault)return 0;
  /* Only alpha and grid dependent terms are reusable. Never cache T. */
  if(p->lee_h!=p->h||p->lee_av!=p->av||p->lee_k!=p->kl){
   p->lee_h=p->h;p->lee_av=p->av;p->lee_k=p->kl;
   p->lee_scale=2.0*p->kl/(PM_HFG*(1.0+al)*p->h*p->h);
  }
  scale=PM_LEE_MODE==1?p->lee_scale:PM_LEE_FE*al*p->rl/p->Ts;
  beta=scale*p->Ts/(al*p->rl);
  rate=free_frac*theta*(theta>0.0?scale:PM_LEE_FC*p->av*p->rv/p->Ts);
  if(!pm_finite(rate)||!pm_finite(beta)||beta<=0.0){pm_die("Invalid local Lee source");return 0;}
  geom=p->V/p->h;
  ls_written_ids[ls_written_count++]=i;
  p->macro=rate;p->ih_pos=pm_max(rate,0.0);p->ih_neg=pm_max(-rate,0.0);
  p->udm[64]=1.0/p->h;p->udm[65]=free_frac/p->h;
  p->udm[66]=p->T;p->udm[67]=beta;p->udm[68]=1.0;p->udm[69]=free_frac;p->udm[70]=p->Ts;
  pm_ih_shadow_area+=geom*(1.0-free_frac);
  pm_closure_audit.usable+=geom*free_frac;
  pm_closure_audit.evap+=p->ih_pos*p->V;pm_closure_audit.cond+=p->ih_neg*p->V;
  pm_ih_heat_W+=rate*PM_HFG*p->V;
 }
 return 1;
}

static int pm_ih_evaluate(double dt)
{
 int i,k;
 pm_ih_heat_W=pm_ih_shadow_area=pm_ih_limited_kg_s=0.0;
 memset(&pm_closure_audit,0,sizeof(pm_closure_audit));
 if(PM_LEE_MODE){
  /* New mesh records start zeroed. In Lee mode only lee_mixed_cells
   * populates these fields. Clear the previous support before reselection
   * so a moving, disappearing or newly dry cell cannot retain a source. */
  for(i=0;i<ls_written_count;i++){
   PMCell *p=&pm_cells[ls_written_ids[i]];
   p->macro=p->ih_pos=p->ih_neg=0.0;
   for(k=PC_IH_GEOM;k<=70;k++)p->udm[k]=0.0;
  }
  ls_written_count=0;
  ls_trace(0,0);
  if(pm_fault)return 0;
  return lee_mixed_cells(dt);
 }
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  p->macro=p->ih_pos=p->ih_neg=0.0;
  for(k=PC_IH_GEOM;k<=(PM_LEE_MODE?70:PC_IH_ERROR);k++)p->udm[k]=0.0;
 }
 if(PM_MACRO_CLOSURE==0)return 1;
 if(!pm_ih_reconstruct())return 0;
 if(pm_macro_variant!=PM_CLOSURE_PROBES){
  if(!pm_ih_evaluate_alternate(dt))return 0;
 }else for(i=0;i<pm_ih_patch_count;i++){
  const PMIHPatch *patch=&pm_ih_patches[i];
  PMCell *p=&pm_cells[patch->host];
  const PMCell *l,*v;
  const double geom=pm_ih_area(patch->s);
  double area,Ts,K=0.0,rate;
  PMIHHeat heat;
  if(patch->liq<0||patch->vap<0){
   p->udm[PC_IH_GEOM]+=geom/p->V;pm_closure_audit.unresolved+=geom;continue;
  }
  l=&pm_cells[patch->liq];v=&pm_cells[patch->vap];
  Ts=PM_MACRO_TSAT_PRESSURE?pm_tsat_pressure(v->p):PM_TSAT_CONST;
  if(PM_MACRO_CLOSURE==2){
   const double rho=PM_MACRO_TSAT_PRESSURE?pm_rhov_sat(Ts):pm_reference_rhov(Ts);
   K=pm_tanasawa_coefficient(rho,PM_HFG,Ts,PM_RV,PM_ACCOMMODATION);
  }
  if(!pm_ih_heat(l->T,v->T,Ts,l->kl/patch->dl,v->kv/patch->dv,PM_HFG,K,PM_MACRO_CLOSURE==2,&heat)){
   pm_die("Invalid one-sided interface heat or vapour saturation state.");return 0;
  }
  if(patch->other>=0&&((heat.flux<0.0&&p->av<=PM_IH_CUT_MIN)||
                        (heat.flux>0.0&&p->av>=1.0-PM_IH_CUT_MIN)))
   p=&pm_cells[patch->other];
  p->udm[PC_IH_GEOM]+=geom/p->V;
  area=pm_ih_available_area(&pm_cells[patch->host],
       patch->other>=0?&pm_cells[patch->other]:NULL,patch->s,patch->normal,dt);
  pm_ih_shadow_area+=geom-area;
  if(area<=0.0)continue;
  rate=heat.flux*area/p->V;
  p->macro+=rate;
  if(rate>0.0)p->ih_pos+=rate;else p->ih_neg-=rate;
  p->udm[PC_IH_ACTIVE]+=area/p->V;
  p->udm[PC_IH_TI]+=area/p->V*heat.TI;
  p->udm[PC_IH_TL]+=area/p->V*l->T;
  p->udm[PC_IH_TV]+=area/p->V*v->T;
  p->udm[PC_IH_PV]+=area/p->V*v->p;
  p->udm[PC_IH_TSAT]+=area/p->V*Ts;
  if(fabs(heat.closure_error)>fabs(p->udm[PC_IH_ERROR]))p->udm[PC_IH_ERROR]=heat.closure_error;
  pm_ih_heat_W+=heat.heat*area;
  pm_closure_audit.usable+=area;
  pm_closure_audit.evap+=pm_max(rate,0.0)*p->V;
  pm_closure_audit.cond+=pm_max(-rate,0.0)*p->V;
  pm_closure_audit.gross_liquid_heat+=fabs(l->kl/patch->dl*(l->T-heat.TI))*area;
  pm_closure_audit.gross_vapor_heat+=fabs(v->kv/patch->dv*(v->T-heat.TI))*area;
  pm_closure_audit.max_heat_error=pm_max(pm_closure_audit.max_heat_error,fabs(heat.closure_error));
 }
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  if(p->udm[PC_IH_ACTIVE]>0.0)
   for(k=PC_IH_TI;k<=PC_IH_TSAT;k++)p->udm[k]/=p->udm[PC_IH_ACTIVE];
 }
 return 1;
}

static void pm_physics_update(Domain *d,double when,PMCounter step,double dt)
{
 int i;double ks,Ts,kf,macro_factor;
 #if PM_TSAT_MODE == 1
 double fixed_rhov;
 #endif
 (void)d;
 if(!Data_Valid_P())return;
 if(!pm_ready||!pm_next_interval(when,step,dt)||!ml_plan_matches((long long)step,when,dt)){
  pm_die("Missing frozen film exchange plan for this physical interval.");return;
 }
 if(!pm_finite(pm_last_commit-pm_seed_time)||pm_last_commit<pm_seed_time){pm_die("Invalid saved seed age.");return;}
#if PM_TSAT_MODE == 1
 fixed_rhov=pm_reference_rhov(PM_TSAT_CONST);
#endif
 for(i=pm_nc;i<pm_nt;i++)pm_cells[i].energy_Tref=pm_cells[i].T;
 if(!pm_ih_evaluate(dt))return;
 pm_cache_step=step;pm_cache_time=when;pm_cache_dt=dt;
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  p->energy_Tref=p->T;
  p->udm[PC_AOV]=p->udm[PC_DELTA]=p->udm[PC_TW]=0.0;
  p->udm[PC_TRIAL]=p->udm[PC_BIRTHS]=p->udm[57]=0.0;
  p->udm[PC_STARTUP_FACTOR]=1.0;
  p->udm[PC_MAC_CONSTITUTIVE]=p->macro;
  p->udm[PC_SEED_AGE]=when-pm_seed_time;
  p->udm[PC_MAC_RAW]=p->macro;
  if(!pm_limit(-p->ih_neg,p->ih_pos,p->av,p->rl,p->rv,dt,PM_MAX_MASS_CO,
                PM_IH_DONOR_FRACTION,&macro_factor,&p->co)){
   pm_die("Interface heat source limiter failed.");return;
  }
  p->macro*=macro_factor;
  pm_ih_limited_kg_s+=(1.0-macro_factor)*(p->ih_pos+p->ih_neg)*p->V;
  p->factor=p->mlraw>0.0?pm_min(p->film_factor,macro_factor):macro_factor;
  if(p->mlraw>0.0)p->co=pm_max(p->co,p->mlraw*dt/pm_min(p->rl,p->rv));
  /* Values from the current trial. None depends on the following wall loop. */
  p->udm[61]=p->macro;p->udm[62]=0.0;
  p->udm[PC_MAC]=p->macro;p->udm[PC_ML_RAW]=p->mlraw;
  p->udm[PC_ML]=p->ml;p->udm[PC_TOTAL]=p->macro+p->ml;
  p->udm[PC_LIMIT]=p->factor;p->udm[PC_CO]=p->co;
  p->udm[PC_QML]=p->ml*PM_HFG;
  p->udm[PC_TIME]=when;p->udm[PC_PABS]=p->p;
  p->udm[PC_TSAT]=p->Ts;
#if PM_TSAT_MODE == 1
  p->udm[PC_RHOV_SAT]=fixed_rhov;
#else
  p->udm[PC_RHOV_SAT]=pm_reference_rhov(p->Ts);
#endif
  p->udm[54]=0.0;p->udm[55]=p->ml;
  p->udm[56]=p->film_factor;
  p->udm[PC_STATUS]=(p->mlraw>0.0?2.0:1.0)+(p->factor<0.999999?10.0:0.0);
 }
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  ks=pm_cells[w->si].kl;Ts=pm_cells[w->si].T;
  kf=(1.0-p->av)*p->kl+p->av*p->kv;
  if(ks<=0.0||kf<=0.0||!pm_finite(Ts)){
   pm_die("Invalid solid/fluid thermal data.");return;
  }
  w->conductance=1.0/(w->ds/ks+w->df/kf);
  w->regular_fraction=1.0-pm_clip(w->film_duration/dt,0.0,1.0);
  w->qbase=w->conductance*(Ts-p->T);
  w->qregular=w->regular_fraction*w->qbase;
  w->q=w->qfilm+w->qregular;
  w->Tw=Ts-w->q*w->ds/ks;
  if(w->base>PM_DRY_DELTA){
   p->udm[PC_AOV]+=w->A/p->V;
   p->udm[PC_DELTA]+=w->base*w->A/p->area;
   p->udm[PC_TRIAL]+=w->trial*w->A/p->area;
  }
  p->udm[PC_TW]+=w->Tw*w->A/p->area;
  p->udm[57]+=w->trial*w->A/p->V;
 }
 pm_cache_valid=1;pm_cache_iter=N_ITER;
}
static void pm_physics_start(Domain *d,int resume)
{
 int i,s;double a,now=(double)CURRENT_TIME,dt=(double)CURRENT_TIMESTEP;
 double step=(double)N_TIME,seed=resume?pm_faces[0].hist[PF_SEED_TIME]:now;
 (void)d;
 if(!pm_finite(now)||now<0.0||!pm_finite(dt)||dt<=0.0||
    (PMCounter)N_TIME<0||(PMCounter)N_TIME>=PM_MAX_EXACT_SAVED_STEP||
    !pm_finite(seed)||seed<0.0||seed>now){
  pm_die("Invalid accepted clock or saved seed origin at start/resume.");return;
 }
 for(i=0;i<pm_nf;i++) {
  PMFace *w=&pm_faces[i];a=pm_cells[w->ci].av;
  if(!resume) {
   for(s=20;s<PM_UDM_COUNT;s++) w->hist[s]=0.0;
   w->hist[PF_ALPHA]=a;
   w->hist[PF_STATE]=a<=PM_WET_ALPHA_V_MAX?PS_WET:PS_UNSEEN;
   w->hist[PF_WET_COUNT]=a<=PM_WET_ALPHA_V_MAX?PM_REWET_STEPS:0;
   w->hist[PF_TIME]=CURRENT_TIME;
   w->hist[PF_STATS_TIME]=CURRENT_TIME;
   w->hist[PF_REJECT]=1.0;
   w->hist[PF_SIGNATURE]=PM_HISTORY_SIGNATURE;
   w->hist[PF_SEED_TIME]=seed;
   w->hist[PF_ACCEPTED_STEP]=step;
   w->hist[PF_RHOL]=pm_cells[w->ci].rl;
  }
  if(!pm_history_config(w,resume))return;
  if(w->hist[PF_SIGNATURE]!=(PM_HISTORY_SIGNATURE)) {pm_die("Resume history signature missing/wrong model; never silently initialize.");return;}
  for(s=20;s<=PF_ACCEPTED_STEP;s++) if(!pm_finite(w->hist[s])) {
   pm_die("Nonfinite persistent face history.");return;
  }
  if(!pm_finite(w->hist[PF_DELTA])||w->hist[PF_DELTA]<0.0||
     !pm_finite(w->hist[PF_ALPHA])||w->hist[PF_ALPHA]<0.0||w->hist[PF_ALPHA]>1.0||
     !pm_finite(w->hist[PF_TIME])||!pm_finite(w->hist[PF_RHOL])||w->hist[PF_RHOL]<=0.0||
     w->hist[PF_STATE]<PS_UNSEEN||w->hist[PF_STATE]>PS_DRY||
     w->hist[PF_STATE]!=(int)w->hist[PF_STATE]||
     w->hist[PF_EVAP]<0.0||w->hist[PF_REWET_COUNT]<0.0||
     w->hist[PF_END_REASON]<0.0||w->hist[PF_END_REASON]>2.0) {
   pm_die("Corrupt/incompatible face history; do not resume this data.");return;
  }
  if(!pm_clock_equal(w->hist[PF_TIME],now,dt)||!pm_clock_equal(w->hist[PF_STATS_TIME],now,dt)||
     w->hist[PF_ACCEPTED_STEP]!=step||w->hist[PF_SEED_TIME]!=seed){
   char detail[256];
   snprintf(detail,sizeof(detail),"Saved wall epoch disagrees with the loaded clock: face %.17g/%.0f vs solver %.17g/%.0f; seed %.17g/%.17g. Reload accepted data.",
            w->hist[PF_TIME],w->hist[PF_ACCEPTED_STEP],now,step,w->hist[PF_SEED_TIME],seed);
   pm_die(detail);return;
  }
 }
 pm_last_commit=now;pm_seed_time=seed;pm_committed_step=N_TIME;pm_geometry_fields();
 if(PM_LEE_MODE)ls_trace(!resume,1);
 for(i=0;i<pm_nc;i++)pm_store_geometry_diagnostics(&pm_cells[i]);
 if(pm_rank()==0)Message("[PM-LEE-BUILD] diag=4 weight=OFF mode=%s Co=%.4g fc=%.6g signature=%.0f fixture=%d cells=%d\n",pm_closure_name(),(double)PM_MAX_MASS_CO,(double)PM_LEE_FC,(double)PM_HISTORY_SIGNATURE,PM_FIXTURE,pm_nc);
 if(pm_rank()==0)Message("[PM STARTUP] seed_t=%.17g accepted_age_s=%.17g ramp_s=%.17g; scope=macro_with_independent_film diagnostics=cell_UDM58_60 epoch=face_UDM47_48\n",
                        pm_seed_time,now-pm_seed_time,(double)PM_STARTUP_RAMP_S);
 if(pm_rank()==0) Message("[PM-P] model=%d %s; cells=%d, physical wall faces=%d, time=%.12g. PARALLEL reference.\n",
  PM_MODEL_KIND,resume?"RESUMED":"NEW HISTORY",pm_nc,pm_nf,(double)CURRENT_TIME);
}
static void pm_prepare_resume_bridge(Domain *d)
{
 int i;double base=(double)CURRENT_TIME,dt=(double)CURRENT_TIMESTEP,target=base+dt;
 if(!pm_accepted_view(base,N_TIME,dt)||!pm_next_interval(target,(PMCounter)N_TIME+1,dt)){
  pm_die("Cannot prepare a representable positive next transient interval.");return;
 }
 pm_bridge_base_step=N_TIME;pm_bridge_base_time=base;
 pm_bridge_pending=1;pm_bridge_used=pm_bridge_locked=0;
 pm_adjust_step=-1;
 pm_cache_valid=0;pm_cache_step=-1;
 ml_plan_exchange(target,(long long)N_TIME+1,dt);
 if(pm_fault)return;
 pm_physics_update(d,target,(PMCounter)N_TIME+1,dt);
 pm_seen_step=(PMCounter)N_TIME+1;pm_seen_time=target;
 for(i=0;i<pm_nt;i++)pm_cells[i].heat_seen=pm_cells[i].transfer_seen=0;
}
static void pm_refresh_bridge_heat(void)
{
 int i;double ks,Ts,kf;
 if(!pm_clock_equal((double)CURRENT_TIME,pm_cache_time,pm_cache_dt)||
    N_TIME!=pm_cache_step||!pm_dt_equal((double)CURRENT_TIMESTEP,pm_cache_dt)){
  pm_die("Frozen restart predictor cannot cross a physical interval or dt change.");return;
 }
 for(i=0;i<pm_nt;i++)pm_cells[i].energy_Tref=pm_cells[i].T;
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  ks=pm_cells[w->si].kl;Ts=pm_cells[w->si].T;
  if(!pm_finite(ks)||ks<=0.0||!pm_finite(Ts)){
   pm_die("Invalid conductivity or temperature in restart interval.");return;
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


static void pm_report(void)
{
 int i,active=0,reject[8]={0};
 double mac=0.0,positive=0.0,ml=0.0,Q=0.0,hmax=0.0,wet_area=0.0,evap=0.0;
 if(pm_rank()!=0)return;
 if(!pm_ready){Message("[PM] Not started.\n");return;}
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  mac+=p->macro*p->V;positive+=pm_max(p->macro,0.0)*p->V;
  ml+=p->udm[PC_ML]*p->V;
 }
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];double delta=w->hist[PF_DELTA];
  if(delta>PM_DRY_DELTA){active++;wet_area+=w->A;hmax=pm_max(hmax,delta);}
  Q+=w->hist[PF_Q]*w->A;evap+=w->hist[PF_EVAP];
  if(w->hist[PF_REJECT]>=0&&w->hist[PF_REJECT]<8)reject[(int)w->hist[PF_REJECT]]++;
 }
 Message("[PM] t=%.12g macro=%.9g " PM_MASS_UNIT " ml=%.9g " PM_MASS_UNIT " Qml=%.9g " PM_HEAT_UNIT " macroPos=%.9g " PM_MASS_UNIT " filmFraction=%.9g active=%d hmax_m=%.9g active_wall_area=%.9g evapCum=%.9g " PM_INVENTORY_UNIT "\n",
  (double)CURRENT_TIME,mac*PM_INTEGRAL_FACTOR,ml*PM_INTEGRAL_FACTOR,Q*PM_INTEGRAL_FACTOR,
  positive*PM_INTEGRAL_FACTOR,positive+ml>0.0?ml/(positive+ml):0.0,active,hmax,
  wet_area*PM_INTEGRAL_FACTOR,evap*PM_INTEGRAL_FACTOR);
 {
  double geometry=0.0,active_area=0.0,closure_error=0.0;
  for(i=0;i<pm_nc;i++){
   const PMCell *p=&pm_cells[i];
   geometry+=p->udm[PC_IH_GEOM]*p->V;
   active_area+=p->udm[PC_IH_ACTIVE]*p->V;
   if(!PM_LEE_MODE)closure_error=pm_max(closure_error,fabs(p->udm[PC_IH_ERROR]));
  }
  Message("[PM-AREA-PROXY] legacy_profile=%d film=%d pressure_sat=%d patches=%d rejected_cuts=%d geometry_m2=%.12g usable_m2=%.12g excluded_film_m2=%.12g discarded_disconnected_m2=%.12g Q_requested_W=%.12g Q_via_mass_W=%.12g gross_limited_kg_s=%.12g max_closure_residual_W_m2=%.12g\n",
    PM_MACRO_CLOSURE,PM_FILM_ENABLED,PM_MACRO_TSAT_PRESSURE,pm_ih_patch_count,pm_ih_cut_rejected,
    geometry*PM_INTEGRAL_FACTOR,active_area*PM_INTEGRAL_FACTOR,pm_ih_shadow_area*PM_INTEGRAL_FACTOR,
    pm_ih_discarded_area*PM_INTEGRAL_FACTOR,pm_ih_heat_W*PM_INTEGRAL_FACTOR,mac*PM_HFG*PM_INTEGRAL_FACTOR,
    pm_ih_limited_kg_s*PM_INTEGRAL_FACTOR,closure_error);
 }
 if(pm_macro_variant==PM_CLOSURE_PROBES)pm_ih_report_probes();
 pm_closure_report("cache");
 Message("[PM] latest wall birth rejection counts 1..7: %d %d %d %d %d %d %d\n",
  reject[1],reject[2],reject[3],reject[4],reject[5],reject[6],reject[7]);
 Message("[PM-P FINAL HEAT] last accepted-state coupling: net=%.9g " PM_HEAT_UNIT " throughput=%.9g " PM_HEAT_UNIT " max|Tfinal-Tref|=%.9g K; UDM46=reference,47=K,48=Tref,49=end-state source,50=dT.\n",
  pm_heat_net_W,pm_heat_throughput_W,pm_heat_max_dT);
}
static void pm_physics_commit(void)
{
 int i,born=0,rewet=0,dried=0;
 double dt,when;
 if(!Data_Valid_P()){pm_die("Cannot accept an invalid transient solution.");return;}
 when=(double)CURRENT_TIME;
 dt=pm_cache_dt;
 if(!pm_next_interval(when,N_TIME,dt)||!ml_plan_matches((long long)N_TIME,when,dt)){
  pm_die("Film history and vapor source must cover the same interval.");return;
 }
 pm_geometry_fields();
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  pm_store_geometry_diagnostics(p);
  p->udm[PC_AOV]=p->udm[PC_DELTA]=p->udm[PC_BIRTHS]=p->udm[57]=0.0;
 }
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  double delta=w->trial,prev=w->hist[PF_ALPHA];
  int prior=(int)w->hist[PF_STATE],wet=p->av<=PM_WET_ALPHA_V_MAX;
  w->hist[PF_EVAP]+=pm_max(0.0,w->base-w->trial)*p->rl*w->A;
  if(w->base>PM_DRY_DELTA&&delta<=PM_DRY_DELTA){
   w->hist[PF_END_REASON]=1.0;
   dried++;
  }
  if(wet&&delta>PM_DRY_DELTA){
   delta=0.0;
   w->hist[PF_END_REASON]=2.0;
   w->hist[PF_REWET_COUNT]+=1.0;
   rewet++;
  }
  if(prev<PM_SWEEP_ALPHA_V&&p->av>=PM_SWEEP_ALPHA_V&&
     p->av-prev>=PM_MIN_SWEEP_ALPHA_CHANGE){
   double crossing=(PM_SWEEP_ALPHA_V-prev)/(p->av-prev);
   w->hist[PF_SWEEP_COUNT]+=1.0;
   w->hist[PF_LAST_SWEEP_T]=when-dt+dt*pm_clip(crossing,0.0,1.0);
   if(delta<=PM_DRY_DELTA){
    double candidate;
    w->predicted=w->speed=w->Rm=w->Ca=0.0;
    candidate=ml_birth_candidate(w,dt,when);
    if(candidate>0.0){
     delta=candidate;
     w->hist[PF_BIRTH]=w->birth_time;
     w->hist[PF_DELTA0]=candidate;
     w->hist[PF_GENERATION]+=1.0;
     w->hist[PF_END_REASON]=0.0;
     p->udm[PC_BIRTHS]+=1.0;
     born++;
    }
    /* Preserve details of the last growing contact-line sweep in CFF. */
    w->hist[PF_SPEED]=w->speed;w->hist[PF_RM]=w->Rm;
    w->hist[PF_CA]=w->Ca;w->hist[PF_REJECT]=w->reject;
    w->hist[PF_PREDICTED]=w->predicted;
   }
  }
  if(wet)w->hist[PF_WET_COUNT]=pm_min(PM_REWET_STEPS,w->hist[PF_WET_COUNT]+1.0);
  else w->hist[PF_WET_COUNT]=0.0;
  w->hist[PF_DELTA]=delta;
  w->hist[PF_ALPHA]=p->av;
  w->hist[PF_TIME]=CURRENT_TIME;
  if(delta>PM_DRY_DELTA){
   w->hist[PF_STATE]=PS_FILM;
   p->udm[PC_AOV]+=w->A/p->V;
   p->udm[PC_DELTA]+=delta*w->A/p->area;
   p->udm[57]+=delta*w->A/p->V;
  }else if(w->hist[PF_WET_COUNT]>=PM_REWET_STEPS||
           (prior==PS_WET&&p->av<PM_SWEEP_ALPHA_V)){
   w->hist[PF_STATE]=PS_WET;
  }else{
   w->hist[PF_STATE]=w->hist[PF_GENERATION]>0.0?PS_DRY:PS_UNSEEN;
  }
  w->hist[PF_STATS_TIME]=CURRENT_TIME;
  w->hist[PF_ACCEPTED_STEP]=(double)N_TIME;
  w->hist[PF_Q]=w->qfilm;w->hist[PF_TW]=w->Tw;
  w->hist[PF_RHOL]=p->rl;
 }
 pm_last_commit=when;
 if((born||rewet||dried)&&pm_rank()==0)
  Message("[FILM-EVENT] step=%lld time=%.17g born=%d rewet=%d dried=%d\n",
   (long long)N_TIME,when,born,rewet,dried);
 if(PM_REPORT_EVERY>0&&N_TIME%PM_REPORT_EVERY==0)pm_report();
}

#endif

#endif
#endif

DEFINE_ADJUST(pmf_tanasawa_axi_update,domain)
{
#if !RP_HOST
 double tm=pmw_now();
#endif
 pm_pressure_sync();
#if !RP_HOST
 if(pm_amr_interpolating){
  pm_die("Solver Adjust entered before AMR rebind completed.");
  if(!pm_gate("AMR before Adjust"))return;
 }
 pm_update(domain);pmw_add(&pmw_adjust_s,tm);pmw_adjust_n++;
#endif
}
DEFINE_LINEARIZED_MASS_TRANSFER(pmf_tanasawa_axi_transfer,c,t,fi,fsi,ti,tsi,lf,lt)
{
 (void)fsi;(void)tsi;
#if !RP_HOST
 if(pm_amr_paused_sources()){if(lf)*lf=0.0;if(lt)*lt=0.0;return 0.0;}
 return pm_transfer(c,t,fi,ti,lf,lt);
#else
 if(lf)*lf=0.0;if(lt)*lt=0.0;return 0.0;
#endif
}
DEFINE_SOURCE(pmf_tanasawa_axi_film_vapor,c,t,dS,eqn)
{
 dS[eqn]=0.0;
#if !RP_HOST
 if(pm_amr_paused_sources())return 0.0;
 /* Only a real request to the pre-bound vapor-phase Mass source is eligible.
  * Never replay film via interphase transfer, Adjust or after data import. */
 if(b24_imp.armed){
  Thread *mix=t?THREAD_SUPER_THREAD(t):NULL;
  if(mix&&PARENT_CELL_THREAD_P(mix))return 0.;
  if(mix&&THREAD_SUB_THREAD(mix,PM_VAPOR_INDEX)!=t)mix=NULL;
  return b24_import_source(c,mix,PM_LIQUID_INDEX,PM_VAPOR_INDEX,1);
 }
 return ml_vapor_source(c,t);
#else
 return 0.0;
#endif
}
DEFINE_SOURCE(pmf_tanasawa_axi_heat,c,t,dS,eqn)
{
 dS[eqn]=0.0;
#if !RP_HOST
 if(pm_amr_paused_sources())return 0.0;
 return pm_energy(c,t,&dS[eqn]);
#else
 return 0.0;
#endif
}
DEFINE_PROFILE(pmf_tanasawa_axi_zero_heat_fluid,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,0);
#endif
}
DEFINE_PROFILE(pmf_tanasawa_axi_zero_heat_solid,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,1);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_step_trace_on)
{
#if !RP_HOST
 pm_accepted_trace_enabled=1;
#endif
}

DEFINE_ON_DEMAND(pmf_tanasawa_axi_step_trace_off)
{
#if !RP_HOST
 pm_accepted_trace_enabled=0;
#endif
}

/* Experimental Fluent callback timing probe. No mesh state or cached step is
 * changed here. Fixed mode does not call this hook. */
DEFINE_DELTAT(pmf_tanasawa_axi_deltat_shadow,d)
{
 const real dt=CURRENT_TIMESTEP;
 (void)d;
#if !RP_NODE
 Message("[PM-DELTAT-SHADOW HOST] step=%lld time_s=%.17g return_dt_s=%.17g\n",
  (long long)N_TIME,(double)CURRENT_TIME,(double)dt);
#endif
#if !RP_HOST
 if(pm_rank()==0)
  Message("[PM-DELTAT-SHADOW COMPUTE] step=%lld time_s=%.17g return_dt_s=%.17g accepted_step=%lld accepted_time_s=%.17g cache_dt_s=%.17g bridge=%d\n",
   (long long)N_TIME,(double)CURRENT_TIME,(double)dt,(long long)pm_committed_step,
   pm_last_commit,pm_cache_dt,pm_bridge_pending);
#endif
 return dt;
}

DEFINE_EXECUTE_AT_END(pmf_tanasawa_axi_commit)
{
#if !RP_HOST
 double tm=pmw_now(),cleanup_start,nested_before;
#endif
 pm_pressure_sync();
#if !RP_HOST
 if(!pm_commit())return;
 nested_before=pm_perf.fields+pm_perf.physics+pm_perf.pair+pm_perf.publish+pm_perf.commit;
 cleanup_start=pmw_now();
 asc_after_commit();
 pmw_add(&pmw_cleanup_s,cleanup_start);
 pmw_cleanup_nested_s+=pm_perf.fields+pm_perf.physics+pm_perf.pair+pm_perf.publish+pm_perf.commit-nested_before;
 pmw_add(&pmw_commit_s,tm);pmw_commit_n++;
 if(N_TIME>0&&N_TIME%500==0&&pmw_last_report_step!=(long long)N_TIME){
  pmw_last_report_step=(long long)N_TIME;pmw_report();
 }
#endif
}
/* Refine only the dominant exterior interface. UDM63 stores both marks. */
#if !RP_HOST
enum {PM_AMR_SLOT=63,PM_AMR_OUTLET=42,PM_AMR_REFINE_RINGS=2,
      PM_AMR_RETAIN_RINGS=3,PM_AMR_WALL_RINGS=2};
static void pm_amr_expand(int *distance,int rings)
{
 int layer,i,j;
 for(layer=1;layer<=rings;layer++){
  for(i=0;i<pm_nc;i++)if(distance[i]==layer){
   const PMCell *cell=&pm_cells[i];
   for(j=0;j<cell->nn;j++){
    int neighbor=pm_neighbors[cell->off+j];
    if(!distance[neighbor])distance[neighbor]=layer+1;
   }
  }
 }
}

static void pm_amr_mark(Domain *d)
{
 int i,best,anchors,outer,inner,refine=0,coarsen=0;
 int *bulk,*gas,*band,*protected_cells;
 (void)d;
 if(!pm_ready||!pm_accepted_view((double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP))
  pm_die("AMR marking requested outside an accepted physical step.");
 if(!pm_gate("AMR accepted step"))return;
 bulk=(int*)calloc((size_t)pm_nc*4,sizeof(int));
 if(!bulk)pm_die("AMR marking allocation failed.");
 if(!pm_gate("AMR mark memory")){free(bulk);return;}
 gas=bulk+pm_nc;band=gas+pm_nc;protected_cells=band+pm_nc;
 best=pm_external_topology(bulk,gas,band,&anchors,&outer,&inner);
 for(i=0;i<pm_nf;i++)protected_cells[pm_faces[i].ci]=1;
 /* A third ring supplies hysteresis. Interior pockets do not pin
  * the old fine mesh when the tracked exterior moves away. */
 pm_amr_expand(band,PM_AMR_RETAIN_RINGS);
 pm_amr_expand(protected_cells,PM_AMR_WALL_RINGS);
 for(i=0;i<pm_nc;i++){
  double mark=0.0;
  if(!protected_cells[i]){
   /* Preserve the original conformal pit mesh through nucleation and
    * contact-line motion. Only the moving external sheet in the pool
    * may request hanging-node refinement. */
   if(band[i]>0&&band[i]<=PM_AMR_REFINE_RINGS+1&&!pm_seed_cell(pm_cells[i].zone)){
    mark=1.0;
    refine++;
   }else if(!band[i]&&(outer>0||!best)){
    /* Native hanging-node adaption merges complete eligible families. */
    mark=2.0;
    coarsen++;
   }
  }
  pm_cells[i].udm[PM_AMR_SLOT]=mark;
 }
 for(i=0;i<pm_nlc;i++){
  PMLocalCell *l=&pm_lc[i];
  C_UDMI(l->c,l->t,PM_AMR_SLOT)=pm_cells[l->gi].udm[PM_AMR_SLOT];
 }
 if(pm_rank()==0)Message("[PM AMR MARK] step=%lld time=%.17g outlet_anchors=%d outer_edges=%d inner_edges=%d refine=%d coarsen_candidates=%d\n",
  (long long)N_TIME,(double)CURRENT_TIME,anchors,outer,inner,refine,coarsen);
 free(bulk);
}

/* Compare only current handles and owned geometry before touching a saved handle. */
static int pm_amr_mesh_matches(Domain *d)
{
 Thread *t;
 cell_t c;
 real x[ND_ND];
 int i=0,match=1;
 thread_loop_c(t,d){
  if(PARENT_CELL_THREAD_P(t)||(!FLUID_THREAD_P(t)&&!SOLID_THREAD_P(t)))continue;
  begin_c_loop_int(c,t){
   if(i>=pm_nlc||pm_lc[i].c!=c||pm_lc[i].t!=t)match=0;
   if(match){
    const PMCell *p=&pm_cells[pm_lc[i].gi];
    C_CENTROID(x,c,t);
    if(x[0]!=p->x||x[1]!=p->y||PM_Z(x)!=p->z||C_VOLUME(c,t)!=p->V)match=0;
   }
   i++;
  }end_c_loop_int(c,t);
 }
 return pm_all_ok(match&&i==pm_nlc);
}

static void pm_amr_rebind(Domain *d)
{
 PMFace *saved;
 int i,count=pm_nf,queries=pm_amr_source_queries;
 if(!pm_amr_interpolating||pm_amr_step!=(PMCounter)N_TIME||
    !pm_clock_equal(pm_amr_time,(double)CURRENT_TIME,(double)CURRENT_TIMESTEP))
  pm_die("AMR transaction has no matching accepted clock.");
#if RP_NODE
 queries=PRF_GISUM1(queries);
#endif
 if(!pm_ready||!pm_accepted_view((double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP))
  pm_die("AMR rebind requested outside an accepted physical step.");
 if(!pm_gate("AMR rebind accepted step"))return;
 if(pm_amr_mesh_matches(d)&&queries==0){
  pm_amr_interpolating=0;
  return;
 }
 saved=(PMFace*)malloc((size_t)count*sizeof(*saved));
 if(!saved)pm_die("AMR wall history snapshot allocation failed.");
 if(!pm_gate("AMR rebind memory")){free(saved);return;}
 memcpy(saved,pm_faces,(size_t)count*sizeof(*saved));
 pm_start(d,1);
 if(!pm_fault){
  if(count!=pm_nf)pm_die("AMR changed the number of protected film faces.");
  for(i=0;i<count&&i<pm_nf;i++){
   const PMFace *a=&saved[i],*b=&pm_faces[i];
   if(a->wall!=b->wall||a->shadow!=b->shadow||a->x!=b->x||a->y!=b->y||a->A!=b->A||
      a->df!=b->df||a->ds!=b->ds||memcmp(a->hist+20,b->hist+20,29*sizeof(double))!=0){
    pm_die("AMR changed protected wall geometry or accepted face history.");break;
   }
  }
 }
 free(saved);
 if(!pm_gate("AMR same-clock wall history"))return;
 pm_amr_interpolating=0;
 if(pm_rank()==0)Message("[PM AMR REBOUND] step=%lld time=%.17g protected_faces=%d interpolation_queries=%d\n",
                         (long long)N_TIME,(double)CURRENT_TIME,count,queries);
}
#endif

DEFINE_ON_DEMAND(pmf_tanasawa_axi_amr_mark)
{
#if !RP_HOST
 pm_amr_mark(Get_Domain(1));
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_amr_begin)
{
#if !RP_HOST
 pm_amr_mark(Get_Domain(1));
 if(!pm_gate("AMR begin"))return;
 pm_amr_step=N_TIME;pm_amr_time=CURRENT_TIME;
 pm_amr_interpolating=1;pm_amr_source_queries=0;
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_amr_rebind)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_amr_rebind(Get_Domain(1));
#endif
}

DEFINE_ON_DEMAND(pmf_tanasawa_axi_start)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_amr_interpolating=0;
 pm_start(Get_Domain(1),0);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_resume)
{
 fprintf(stderr,"[PM-HN] resume entered\n");fflush(stderr);
 pm_pressure_sync();
#if !RP_HOST
 fprintf(stderr,"[PM-HN rank %d] past pressure sync\n",pm_rank());fflush(stderr);
 pm_amr_interpolating=0;
 pm_start(Get_Domain(1),1);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_report)
{
#if !RP_HOST
 if(!pm_gate("report callback status"))return;
 pm_report();
#endif
}

/* Run while paused BETWEEN accepted time steps, after matching preparation.
 * Verification is collective; source callbacks NEVER call these routines. */

/* A dt-only change at a paused, accepted boundary can reuse the topology.
 * After a read or mesh change, the driver must use the full resume path. */
DEFINE_ON_DEMAND(pmf_tanasawa_axi_retime)
{
 pm_pressure_sync();
#if !RP_HOST
 Domain *d=Get_Domain(1);
 if(!pm_ready||!pm_accepted_view((double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP))
  pm_die("Retime requires a prepared accepted boundary with the same mesh; after reading data or adapting, execute resume.");
 if(!pm_gate("accepted boundary retime"))return;
 if(!pm_collect(d,0)||!pm_gate("retime owner exchange"))return;
 pm_prepare_resume_bridge(d);
 if(!pm_gate("retime interval plan"))return;
 pm_pair_energy();
 if(!pm_gate("retime paired heat"))return;
 if(pm_rank()==0)Message("[PM RETIME] accepted=%.17g/%lld next=%.17g/%lld dt=%.17g; saved seed=%.17g\n",
  pm_last_commit,(long long)pm_committed_step,pm_cache_time,(long long)pm_cache_step,pm_cache_dt,pm_seed_time);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_fast_profile)
{
#if !RP_HOST
 if(!pm_gate("FAST profile status"))return;
 pm_fast_profile_print();
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_fast_profile_reset)
{
#if !RP_HOST
 if(!pm_gate("FAST profile reset status"))return;
 pm_fast_profile_clear();
#endif
}
/* For comparison on immutable case/data. No phase source, field or wall
 * history is published. Run only before starting or resuming physics. */
#if !RP_HOST
static void pm_select_closure(enum PMMacroVariant variant)
{
 Domain *d=Get_Domain(1);
 /* Fresh CFF loads can probe the source before resume. */
 if(!pm_ready){pm_fault=0;pm_fault_text[0]='\0';}
 if(variant!=(PM_LEE_MODE?PM_CLOSURE_LEE:PM_CLOSURE_LOCAL_TANA))
  pm_die("This build locks the macro law to its compiled profile.");
 if(variant!=PM_CLOSURE_PROBES&&(PM_MACRO_CLOSURE!=2||PM_MACRO_TSAT_PRESSURE))
  pm_die("Alternative closures require the fixed-Tsat Tanasawa profile.");
 if(pm_ready&&!pm_accepted_view((double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP))
  pm_die("Select a macro closure only before start/resume or at a paused accepted physical boundary.");
 if(!pm_gate("closure selection"))return;
 pm_macro_variant=variant;pm_ih_cache=0;
 if(pm_ready){
  if(!pm_collect(d,0)||!pm_gate("closure switch owner exchange"))return;
  pm_prepare_resume_bridge(d);
  if(!pm_gate("closure next-interval predictor"))return;
  pm_pair_energy();
  if(!pm_gate("closure paired heat"))return;
 }
 if(pm_rank()==0)Message("[PM-CLOSURE-SELECT] mode=%s step=%lld time=%.17g ready=%d\n",
                         pm_closure_name(),(long long)N_TIME,(double)CURRENT_TIME,pm_ready);
}
#endif
DEFINE_ON_DEMAND(pmf_tanasawa_axi_closure_adaptive_lee)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_select_closure(PM_CLOSURE_LEE);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_closure_local_tanasawa)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_select_closure(PM_CLOSURE_LOCAL_TANA);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_b24_arm)
{
#if !RP_HOST
 int ok=b24_read_ticket();
 if(!pm_all_ok(ok)){
  b24_imp.armed=0;
  Error("[B24-CFF MISS] Cannot arm the one-shot, fixed-mesh Lee B CFF reader. Check ticket, cwd and profile.\n");return;
 }
 b24_imp.armed=1;
 if(pm_rank()==0)Message("[B24-CFF ARM] step=%lld iter=%lld time=%.17g cells=%d expected_nonzero=%d\n",
  b24_imp.step,b24_imp.iter,b24_imp.time,b24_imp.n,b24_imp.expected);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_axi_b24_disarm)
{
#if !RP_HOST
 B24Import *b=&b24_imp;
 int n=b->nonzero,h=b->hits,m=b->misses,q=b->queries,own=b->owned,ok;
 B24Import *f=&b24_film;
 int fn=f->nonzero,fh=f->hits,fm=f->misses,fq=f->queries,fo=f->owned,fok;
 free(f->value);f->value=NULL;free(f->seen);f->seen=NULL;
 b->armed=0;
 free(b->value);b->value=NULL;free(b->seen);b->seen=NULL;
#if RP_NODE
 n=PRF_GISUM1(n); h=PRF_GISUM1(h); m=PRF_GISUM1(m);
 q=PRF_GISUM1(q); own=PRF_GISUM1(own);
 fn=PRF_GISUM1(fn); fh=PRF_GISUM1(fh); fm=PRF_GISUM1(fm);
 fq=PRF_GISUM1(fq); fo=PRF_GISUM1(fo);
#endif
 fok=pm_all_ok(fq>0&&fm==0&&fh==fq&&fo==f->n&&fn==f->expected);
 if(pm_rank()==0)Message("[B24-CFF FILM] step=%lld requested=%d queries=%d hits=%d misses=%d owned=%d/%d nonzero=%d/%d status=%s\n",
    b->step,fq>0,fq,fh,fm,fo,f->n,fn,f->expected,fq==0?"NOT_REQUESTED":(fok?"MATCHED":"INCOMPLETE"));
 ok=pm_all_ok(fok&&own==b->n&&b->done&&b->once&&n==b->expected&&n>0&&m==0&&h==q&&
     (long long)N_TIME==b->step&&(long long)N_ITER==b->iter&&pm_dt_equal((double)CURRENT_TIMESTEP,2.5e-7)&&pm_clock_equal((double)CURRENT_TIME,b->time,(double)CURRENT_TIMESTEP));
 if(pm_rank()==0)Message("[B24-CFF DISARM] step=%lld queries=%d hits=%d misses=%d owned=%d/%d nonzero=%d/%d ok=%d\n",
    b->step,q,h,m,own,b->n,n,b->expected,ok);
 if(!ok){Error("[B24-CFF MISS] CFF import failed owner source coverage. Stop before solving.\n");return;}
#endif
}

DEFINE_EXECUTE_AFTER_CASE(pmf_tanasawa_axi_after_case,libname)
{
 (void)libname;
#if !RP_HOST
 b24_imp.armed=0;
 pm_accepted_trace_enabled=1;
 pm_macro_variant=PM_LEE_MODE?PM_CLOSURE_LEE:PM_CLOSURE_LOCAL_TANA;
 pm_invalidate_runtime();
 asc_after_read_reset();
#endif
}
DEFINE_EXECUTE_AFTER_DATA(pmf_tanasawa_axi_after_data,libname)
{
 (void)libname;
#if !RP_HOST
 if(b24_imp.armed){b24_imp.armed=0;b24_imp.done=1;}
 pm_accepted_trace_enabled=1;
 pm_macro_variant=PM_LEE_MODE?PM_CLOSURE_LEE:PM_CLOSURE_LOCAL_TANA;
 pm_invalidate_runtime();
 asc_after_read_reset();
#endif
#if RP_HOST || !RP_NODE
 Message("[PM FINAL] %s data read: RAM invalidated. Set dt, then execute matching *_resume. Failed-step fields are NOT accepted history.\n",PM_RELEASE_BUILD);
#endif
}
DEFINE_EXECUTE_ON_LOADING(pmf_tanasawa_axi_version,libname)
{
#if RP_HOST || !RP_NODE
 Message("[PM FINAL] %s library=%s geometry=%d model=%d signature=%.0f; file=%s built=%s %s\n",
  PM_RELEASE_BUILD,libname,PM_GEOMETRY,PM_MODEL_KIND,(double)PM_HISTORY_SIGNATURE,__FILE__,__DATE__,__TIME__);
#else
 (void)libname;
#endif
}



/* AXIS DROP CLEANUP DIAGNOSTIC, 2026-11-04, Fluent 2025 R1.
 * Integrated cleanup kernel. Compile this integrated source once.
 * NOT a phase-change law and NOT a conservative physical model.
 * PREVIEW first. APPLY patches selected liquid threshold cores to pure vapor.
 * Native heat resistance, Lee coefficients, film thickness and limiters are
 * unchanged. No UDM or film-history write is performed.
 * After APPLY: save a NEW pair, execute matching RFIX resume before solving.
 * Automatic execution is gated to an accepted physical-step boundary.
 */
#include "udf.h"
#include "sg.h"
#include "sg_mphase.h"
#include "para.h"
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <float.h>
#include <math.h>

#if !RP_2D
#error "axis_drop_cleanup requires 2D AXISYMMETRIC Fluent, not 3D."
#endif
#if !RP_DOUBLE
#error "axis_drop_cleanup requires DOUBLE precision."
#endif

#define ASC_BUILD "TAN_AXI_AXIS_EXPLICIT_TIMELAYER_20261129"
#define ASC_LIQUID_INDEX 0
#define ASC_VAPOR_INDEX 1
#define ASC_LIQUID_THRESHOLD 0.5
#define ASC_MAX_EQ_DIAMETER_M 250.0e-6
#define ASC_RESET_HISTORY 0
#define ASC_MAX_CELLS 200000
#define ASC_MAX_NEIGHBORS 64
#define ASC_HFG 2.2564e6
#define ASC_PI 3.1415926535897932384626433832795
#define ASC_AXIS_TOL_M 1.0e-12
#define ASC_CW 16
#define ASC_EW 6
/* Cell packet: zone,x,r,V_per_radian,av,rhol,rhov,T,U,V,flags,owner,
 *             rho_mix,H_mix,H_liquid,H_vapor. */
enum {ASC_AXIS=1,ASC_WALL=2,ASC_OUTLET=4};
enum {ASC_MIX_PREVIOUS=1,ASC_MIX_CURRENT=2};

#if !RP_HOST
typedef struct {
 cell_t c;Thread *t;int gi,selected;
 unsigned phase_present[2],mix_present;
 real phase_old[2][4],mix_old[6];
} ASCLocal;
typedef struct {int n,ne,nlocal,mix_time_layer;real *cells,*edges;ASCLocal *local;
 int *parent,*count,*flags,*selected;double *vliq;} ASCGraph;
static int asc_fault=0;
static char asc_fault_text[256];
static int asc_preview_valid=0;
static uint64_t asc_preview_hash=0;
static int asc_apply_count=0;
static double asc_last_apply_time=-1.0;

static int asc_finite(double x){return x==x&&fabs(x)<=DBL_MAX;}
static int asc_rank(void){
#if RP_NODE
 return myid;
#else
 return 0;
#endif
}
static int asc_nranks(void){
#if RP_NODE
 return compute_node_count;
#else
 return 1;
#endif
}
static int asc_all_ok(int value){
#if RP_NODE
 return PRF_GILOW1(value);
#else
 return value;
#endif
}
static int asc_any(int value){
#if RP_NODE
 return PRF_GIHIGH1(value);
#else
 return value;
#endif
}
static void asc_fail(const char *s){
 if(!asc_fault){strncpy(asc_fault_text,s,sizeof(asc_fault_text)-1);asc_fault_text[sizeof(asc_fault_text)-1]='\0';}
 asc_fault=1;
}
static int asc_gate(const char *stage){
 if(asc_all_ok(!asc_fault))return 1;
 if(asc_fault)Message("[ASC rank=%d] %s: %s\n",asc_rank(),stage,asc_fault_text);
 asc_preview_valid=0;
#if RP_NODE
 PRF_GSYNC();
#endif
 Error("[ASC] Collective abort at %s. No successful cleanup receipt. Reload a valid independent copy.\n",stage);
 return 0;
}
static int asc_owned(cell_t c,Thread *t){
#if RP_NODE
 return C_PART(c,t)==myid;
#else
 (void)c;(void)t;return 1;
#endif
}
static int asc_owner_count(Thread *t){
 cell_t c;int n=0;
 begin_c_loop_int(c,t){
  if(!asc_owned(c,t))asc_fail("Interior cell not owned by local rank.");
  n++;
 }end_c_loop_int(c,t)
 return n;
}
static void asc_require_storage(Thread *t,int sv,const char *name,int nowner){
 if(NULLP(THREAD_STORAGE(t,sv))){
  Message("[ASC MISSING rank=%d] field=%s slot=%d thread=%d owners=%d\n",
   asc_rank(),name,sv,THREAD_ID(t),nowner);
  asc_fail("Missing current owner phase/mix storage; see ASC MISSING field/thread detail.");
 }
}
static void asc_release(ASCGraph *g){
 free(g->cells);free(g->edges);free(g->local);free(g->parent);
 free(g->count);free(g->flags);free(g->selected);free(g->vliq);
 memset(g,0,sizeof(*g));
}
static real *asc_gather(real *local,int n,int width,int cap,int *total){
 int r,k,off=0,nn=asc_nranks(),rank=asc_rank(),*counts=NULL;real *all=NULL;
 counts=(int*)calloc((size_t)nn,sizeof(int));
 if(!counts)asc_fail("Count allocation failed.");
 if(!asc_gate("count allocation")){free(counts);return NULL;}
 counts[rank]=n;
#if RP_NODE
 if(rank==0){for(r=1;r<nn;r++)PRF_CRECV_INT(r,counts+r,1,6410);}
 else PRF_CSEND_INT(0,counts+rank,1,6410);
 if(rank==0){for(r=1;r<nn;r++)PRF_CSEND_INT(r,counts,nn,6411);}
 else PRF_CRECV_INT(0,counts,nn,6411);
#endif
 for(r=0;r<nn;r++){
  if(counts[r]<0||counts[r]>cap||off>cap-counts[r])asc_fail("Owner packet count overflow.");
  if(!asc_fault)off+=counts[r];
 }
 if(width<1||off>INT_MAX/width)asc_fail("MPI element count overflow.");
 if(!asc_gate("packet size")){free(counts);return NULL;}
 *total=off;all=(real*)calloc((size_t)(off?off:1)*(size_t)width,sizeof(real));
 if(!all)asc_fail("Global packet allocation failed.");
 if(!asc_gate("packet allocation")){free(counts);free(all);return NULL;}
 off=0;
 for(r=0;r<nn;r++){
  k=counts[r]*width;
  if(r==0&&rank==0&&k)memcpy(all,local,(size_t)k*sizeof(real));
#if RP_NODE
  if(r>0&&k){
   if(rank==r)PRF_CSEND_REAL(0,local,k,6412);
   if(rank==0)PRF_CRECV_REAL(r,all+off*width,k,6412);
  }
#endif
  off+=counts[r];
 }
#if RP_NODE
 if(rank==0){for(r=1;r<nn;r++)if(off)PRF_CSEND_REAL(r,all,off*width,6413);}
 else if(off)PRF_CRECV_REAL(0,all,off*width,6413);
#endif
 free(counts);return all;
}
static int asc_keycmp(const real *a,const real *b){
 int k;for(k=0;k<3;k++){if(a[k]<b[k])return -1;if(a[k]>b[k])return 1;}return 0;
}
static int asc_cellcmp(const void *a,const void *b){return asc_keycmp((const real*)a,(const real*)b);}
/* Preserve exact owner keys first. Hanging-face ghost centroids may
 * differ at roundoff; accept only one same-zone leaf owner in that range. */
static int asc_find(const ASCGraph *g,const real *key){
 int lo=0,hi=g->n-1,m,cmp,i,found=-1;
 double ex=64.0*DBL_EPSILON*fmax(1.0e-3,fabs(key[1]));
 double er=64.0*DBL_EPSILON*fmax(1.0e-3,fabs(key[2]));
 if(!asc_finite(key[0])||!asc_finite(key[1])||!asc_finite(key[2]))return -1;
 while(lo<=hi){m=lo+(hi-lo)/2;cmp=asc_keycmp(key,g->cells+m*ASC_CW);
  if(!cmp)return m;if(cmp<0)hi=m-1;else lo=m+1;
 }
 lo=0;hi=g->n;
 while(lo<hi){
  const real *p;
  m=lo+(hi-lo)/2;p=g->cells+m*ASC_CW;
  if(p[0]<key[0]||(p[0]==key[0]&&p[1]<key[1]-ex))lo=m+1;
  else hi=m;
 }
 for(i=lo;i<g->n;i++){
  const real *p=g->cells+i*ASC_CW;
  if(p[0]!=key[0]||p[1]>key[1]+ex)break;
  if(fabs(p[1]-key[1])<=ex&&fabs(p[2]-key[2])<=er){
   if(found>=0)return -1;
   found=i;
  }
 }
 return found;
}
static int asc_other(cell_t c,Thread *t,face_t f,Thread *ft,cell_t *cn,Thread **tn){
 Thread *t0,*t1;
 /* Traverse actual interior leaf faces. Keep original boundary exclusions. */
 if(!ft||PARENT_FACE_THREAD_P(ft)||NULL_FACE_P(f)||
    !INTERNAL_FACE_THREAD_P(ft)||THREAD_TYPE(ft)!=THREAD_F_INTERIOR)return 0;
 t0=F_C0_THREAD(f,ft);t1=F_C1_THREAD(f,ft);
 if(!t0||!t1||PARENT_CELL_THREAD_P(t0)||PARENT_CELL_THREAD_P(t1))return 0;
 if(t0==t&&F_C0(f,ft)==c){*cn=F_C1(f,ft);*tn=t1;}
 else if(t1==t&&F_C1(f,ft)==c){*cn=F_C0(f,ft);*tn=t0;}
 else return 0;
 return !NULL_CELL_P(*cn)&&FLUID_THREAD_P(*tn);
}
static int asc_root(int *parent,int i){
 int r=i,j;
 while(parent[r]!=r)r=parent[r];
 while(parent[i]!=i){j=parent[i];parent[i]=r;i=j;}return r;
}
static void asc_union(int *parent,int a,int b){
 a=asc_root(parent,a);b=asc_root(parent,b);
 if(a==b)return;if(a<b)parent[b]=a;else parent[a]=b;
}
static double asc_diameter(double physical_liquid_volume){
 return physical_liquid_volume>0.0?pow(6.0*physical_liquid_volume/ASC_PI,1.0/3.0):0.0;
}
static int asc_collect(Domain *d,ASCGraph *g){
 Thread *t,*tl,*tv,*ft,*ft_parent,*tn;cell_t c,cn;face_t f,parent;
 int nc=0,ne=0,i,j,n,k,leaf_status,flags,nowner;real *lc=NULL,*le=NULL,*p,*e;
 PMFaceLeaves leaves;
 real x[ND_ND],xn[ND_ND];double area,vol,tri,x0,y0,x1,y1;
 if(!d||!Data_Valid_P()||!rp_axi||DOMAIN_N_DOMAINS(d)!=2)
  asc_fail("Require valid two-phase 2D-axisymmetric mixture fields.");
 if(!asc_gate("precondition"))return 0;
 thread_loop_c(t,d){
  if(PARENT_CELL_THREAD_P(t)||!FLUID_THREAD_P(t))continue;
  nowner=asc_owner_count(t);
  if(!nowner)continue; /* Empty local zones legitimately lack field storage. */
  if(THREAD_SUB_THREADS(t)==NULL){asc_fail("Missing mixture phase threads.");continue;}
  tl=THREAD_SUB_THREAD(t,ASC_LIQUID_INDEX);tv=THREAD_SUB_THREAD(t,ASC_VAPOR_INDEX);
  if(!tl||!tv){asc_fail("Require liquid0 and vapor1.");continue;}
  asc_require_storage(t,SV_DENSITY,"mixture-rho",nowner);
  asc_require_storage(t,SV_H,"mixture-H",nowner);
  asc_require_storage(tl,SV_DENSITY,"liquid-rho",nowner);
  asc_require_storage(tv,SV_DENSITY,"vapor-rho",nowner);
  asc_require_storage(tl,SV_H,"liquid-H",nowner);
  asc_require_storage(tv,SV_H,"vapor-H",nowner);
  asc_require_storage(tl,SV_VOF_N,"liquid-VOF-current",nowner);
  asc_require_storage(tv,SV_VOF_N,"vapor-VOF-current",nowner);
  if(asc_fault)continue;
  begin_c_loop_int(c,t){
   if(!asc_owned(c,t)){asc_fail("Interior cell not owned by local rank.");continue;}
   nc++;
   c_face_loop(c,t,n){
    parent=C_FACE(c,t,n);ft_parent=C_FACE_THREAD(c,t,n);
    if(NULL_FACE_P(parent)||!ft_parent){asc_fail("Invalid cleanup leaf face reference.");continue;}
    pm_face_leaves_begin(&leaves,parent,ft_parent);
    while((leaf_status=pm_face_leaves_next(&leaves,&f,&ft))>0)
     if(asc_other(c,t,f,ft,&cn,&tn))ne++;
    if(leaf_status<0)asc_fail("Invalid parent topology in cleanup graph count.");
   }
  }end_c_loop_int(c,t)
 }
 if(nc>ASC_MAX_CELLS||ne>ASC_MAX_CELLS*ASC_MAX_NEIGHBORS)asc_fail("Local geometry cap exceeded.");
 if(!asc_gate("geometry count"))return 0;
 lc=(real*)calloc((size_t)(nc?nc:1)*ASC_CW,sizeof(real));
 le=(real*)calloc((size_t)(ne?ne:1)*ASC_EW,sizeof(real));
 g->local=(ASCLocal*)calloc((size_t)(nc?nc:1),sizeof(ASCLocal));g->nlocal=nc;
 if(!lc||!le||!g->local)asc_fail("Local packet allocation failed.");
 if(!asc_gate("local allocation"))goto bad;
 i=j=0;
 thread_loop_c(t,d){
  if(PARENT_CELL_THREAD_P(t)||!FLUID_THREAD_P(t))continue;
  if(!asc_owner_count(t))continue;
  tl=THREAD_SUB_THREAD(t,ASC_LIQUID_INDEX);tv=THREAD_SUB_THREAD(t,ASC_VAPOR_INDEX);
  begin_c_loop_int(c,t){
   p=lc+i*ASC_CW;C_CENTROID(x,c,t);g->local[i].c=c;g->local[i].t=t;
   p[0]=THREAD_ID(t);p[1]=x[0];p[2]=x[1];p[3]=C_VOLUME(c,t);
   p[4]=C_VOF(c,tv);p[5]=C_R(c,tl);p[6]=C_R(c,tv);p[7]=C_T(c,t);
   p[8]=C_U(c,t);p[9]=C_V(c,t);p[11]=asc_rank();
   p[12]=C_R(c,t);p[13]=C_H(c,t);p[14]=C_H(c,tl);p[15]=C_H(c,tv);
   area=vol=0.0;flags=0;
   c_face_loop(c,t,n){
    parent=C_FACE(c,t,n);ft_parent=C_FACE_THREAD(c,t,n);
    if(NULL_FACE_P(parent)||!ft_parent){asc_fail("Invalid cleanup leaf face reference.");continue;}
    pm_face_leaves_begin(&leaves,parent,ft_parent);
    while((leaf_status=pm_face_leaves_next(&leaves,&f,&ft))>0){
    if(F_NNODES(f,ft)!=2){asc_fail("Require convex two-node-edge leaf cells.");continue;}
    x0=NODE_X(F_NODE(f,ft,0));y0=NODE_Y(F_NODE(f,ft,0));
    x1=NODE_X(F_NODE(f,ft,1));y1=NODE_Y(F_NODE(f,ft,1));
    tri=.5*fabs((x0-x[0])*(y1-x[1])-(x1-x[0])*(y0-x[1]));
    area+=tri;vol+=tri*(x[1]+y0+y1)/3.0;
    if(THREAD_TYPE(ft)==THREAD_F_AXIS){
     if(fabs(y0)>ASC_AXIS_TOL_M||fabs(y1)>ASC_AXIS_TOL_M)asc_fail("Axis boundary does not lie at r=0.");
     flags|=ASC_AXIS;
    }
    if(THREAD_TYPE(ft)==THREAD_F_WALL)flags|=ASC_WALL;
    if(THREAD_TYPE(ft)==THREAD_F_POUTLET)flags|=ASC_OUTLET;
    if(asc_other(c,t,f,ft,&cn,&tn)){
     e=le+j++*ASC_EW;C_CENTROID(xn,cn,tn);
     e[0]=THREAD_ID(t);e[1]=x[0];e[2]=x[1];e[3]=THREAD_ID(tn);e[4]=xn[0];e[5]=xn[1];
    }
    }
    if(leaf_status<0)asc_fail("Invalid parent topology in cleanup graph geometry.");
   }
   p[10]=flags;
   for(k=0;k<ASC_CW;k++)if(!asc_finite(p[k]))asc_fail("Nonfinite current owner packet.");
   if(area<=0.0||p[3]<=0.0||x[1]<0.0||fabs(vol-p[3])>1e-6*p[3])
    asc_fail("One-radian geometric volume check failed; fixed convex axisymmetric mesh only.");
   if(p[4]<0.0||p[4]>1.0||p[5]<=0.0||p[6]<=0.0||p[12]<=0.0||p[7]<=0.0)
    asc_fail("Invalid phase fraction,density or temperature.");
   if(fabs((double)C_VOF(c,tl)+p[4]-1.0)>1e-8)asc_fail("Current liquid+vapor VOF does not equal1.");
   i++;
  }end_c_loop_int(c,t)
 }
 if(i!=nc||j!=ne)asc_fail("Owner extraction count changed.");
 if(!asc_gate("owner extraction"))goto bad;
 g->cells=asc_gather(lc,nc,ASC_CW,ASC_MAX_CELLS,&g->n);
 if(!g->cells)goto bad;
 g->edges=asc_gather(le,ne,ASC_EW,ASC_MAX_CELLS*ASC_MAX_NEIGHBORS,&g->ne);
 if(!g->edges)goto bad;
 if(g->n<=0)asc_fail("No global owner fluid cells.");
 qsort(g->cells,(size_t)g->n,ASC_CW*sizeof(real),asc_cellcmp);
 for(i=1;i<g->n;i++)if(!asc_cellcmp(g->cells+(i-1)*ASC_CW,g->cells+i*ASC_CW))
  asc_fail("Duplicate global geometry key; coincident cells unsupported.");
 for(i=0;i<g->nlocal;i++){
  real key[3];ASCLocal *l=g->local+i;C_CENTROID(x,l->c,l->t);
  key[0]=THREAD_ID(l->t);key[1]=x[0];key[2]=x[1];l->gi=asc_find(g,key);
  if(l->gi<0||g->cells[l->gi*ASC_CW+11]!=(real)asc_rank())asc_fail("Missing/mismatched local owner key.");
 }
 if(!asc_gate("global keys"))goto bad;
 free(lc);free(le);return 1;
bad:
 free(lc);free(le);return 0;
}
static int asc_select(ASCGraph *g){
 int i,a,b,r,biggest=-1,axis_cells=0,outlet_cells=0;double biggest_volume=-1.0;
 g->parent=(int*)malloc((size_t)g->n*sizeof(int));g->count=(int*)calloc((size_t)g->n,sizeof(int));
 g->flags=(int*)calloc((size_t)g->n,sizeof(int));g->selected=(int*)calloc((size_t)g->n,sizeof(int));
 g->vliq=(double*)calloc((size_t)g->n,sizeof(double));
 if(!g->parent||!g->count||!g->flags||!g->selected||!g->vliq)asc_fail("Component allocation failed.");
 if(!asc_gate("component allocation"))return 0;
 for(i=0;i<g->n;i++){
  g->parent[i]=1.0-g->cells[i*ASC_CW+4]>=ASC_LIQUID_THRESHOLD?i:-1;
  if((int)g->cells[i*ASC_CW+10]&ASC_AXIS)axis_cells++;
  if((int)g->cells[i*ASC_CW+10]&ASC_OUTLET)outlet_cells++;
 }
 if(!axis_cells||!outlet_cells)asc_fail("Require actual axis and pressure-outlet boundary cells; no implicit substitutes.");
 for(i=0;i<g->ne;i++){
  real *e=g->edges+i*ASC_EW;a=asc_find(g,e);b=asc_find(g,e+3);
  if(a<0||b<0||a==b){asc_fail("Unmapped/self leaf interior adjacency; check current leaf owner keys.");continue;}
  if(g->parent[a]>=0&&g->parent[b]>=0)asc_union(g->parent,a,b);
 }
 if(!asc_gate("component graph"))return 0;
 for(i=0;i<g->n;i++)if(g->parent[i]>=0){
  real *p=g->cells+i*ASC_CW;r=asc_root(g->parent,i);g->parent[i]=r;
  g->count[r]++;g->flags[r]|=(int)p[10];g->vliq[r]+=(1.0-p[4])*p[3]*(2.0*ASC_PI);
 }
 for(i=0;i<g->n;i++)if(g->count[i]&&g->vliq[i]>biggest_volume){biggest=i;biggest_volume=g->vliq[i];}
 if(biggest<0){asc_fail("No liquid threshold component; nothing to classify.");return asc_gate("liquid component");}
 for(i=0;i<g->n;i++)if(g->count[i]){
  g->selected[i]=(i!=biggest)&&!!(g->flags[i]&ASC_AXIS)&&!(g->flags[i]&(ASC_WALL|ASC_OUTLET))&&
   asc_diameter(g->vliq[i])<=ASC_MAX_EQ_DIAMETER_M;
 }
 for(i=0;i<g->nlocal;i++){
  ASCLocal *l=g->local+i;r=g->parent[l->gi];l->selected=r>=0&&g->selected[r];
 }
 return 1;
}
static uint64_t asc_fingerprint(const ASCGraph *g){
 const unsigned char *s;size_t k,n;uint64_t h=UINT64_C(1469598103934665603);
 double clock_values[3]={(double)CURRENT_TIME,(double)N_TIME,(double)CURRENT_TIMESTEP};
 s=(const unsigned char*)clock_values;n=sizeof(clock_values);
 for(k=0;k<n;k++){h^=s[k];h*=UINT64_C(1099511628211);}
 s=(const unsigned char*)g->cells;n=(size_t)g->n*ASC_CW*sizeof(real);
 for(k=0;k<n;k++){h^=s[k];h*=UINT64_C(1099511628211);}
 s=(const unsigned char*)g->edges;n=(size_t)g->ne*ASC_EW*sizeof(real);
 for(k=0;k<n;k++){h^=s[k];h*=UINT64_C(1099511628211);}
 return h;
}
static void asc_report(const ASCGraph *g,const char *mode){
 int i,r,nc=0,ncomp=0;double ml=0.0,mv=0.0,dm=0.0,dh=0.0,du=0.0,dv=0.0,dk=0.0;
 if(asc_rank()!=0)return;
 for(i=0;i<g->n;i++)if(g->selected[i]){
  ncomp++;
  Message("[ASC COMPONENT] mode=%s root=%d cells=%d Deq_um=%.12g Vliq_m3=%.12g flags=%d\n",
   mode,i,g->count[i],asc_diameter(g->vliq[i])*1e6,g->vliq[i],g->flags[i]);
 }
 for(i=0;i<g->n;i++){
  real *p=g->cells+i*ASC_CW;double V=p[3]*(2*ASC_PI);
  double delta_rho=(1.0-p[4])*(p[6]-p[5]);
  r=g->parent[i];if(r<0||!g->selected[r])continue;nc++;
  ml+=(1-p[4])*p[5]*V;mv+=(1-p[4])*p[6]*V;dm+=delta_rho*V;
  dh+=(1.0-p[4])*(p[6]*p[15]-p[5]*p[14])*V;
  du+=delta_rho*p[8]*V;dv+=delta_rho*p[9]*V;
  dk+=.5*delta_rho*(p[8]*p[8]+p[9]*p[9])*V;
 }
 Message("[ASC %s] t=%.17g step=%lld ranks=%d threshold=%.9g maxDeq_um=%.9g components=%d cells=%d "
         "removed_liquid_kg=%.17g added_vapor_kg=%.17g delta_total_mass_kg=%.17g "
         "delta_material_enthalpy_J=%.17g delta_axial_momentum_kg_m_s=%.17g "
         "delta_radial_momentum_kg_m_s=%.17g delta_kinetic_J=%.17g latent_equivalent_J=%.17g "
         "NONPHYSICAL_PATCH=1 MASS_CONSERVATIVE=0 T_P_U_UNCHANGED=1 RESET_HISTORY=%d UDM_WRITES=0\n",
         mode,(double)CURRENT_TIME,(long long)N_TIME,asc_nranks(),(double)ASC_LIQUID_THRESHOLD,
         (double)(ASC_MAX_EQ_DIAMETER_M*1e6),ncomp,nc,ml,mv,dm,dh,du,dv,dk,ml*ASC_HFG,ASC_RESET_HISTORY);
}
static int asc_phase_svar(int k){
 switch(k){case 0:return SV_VOF;case 1:return SV_VOF_NORM;case 2:return SV_VOF_M1;default:return SV_VOF_M2;}
}
static int asc_mix_svar(int k){
 switch(k){case 0:return SV_DENSITY;case 1:return SV_H;case 2:return SV_DENSITY_M1;
  case 3:return SV_DENSITY_M2;case 4:return SV_H_M1;default:return SV_H_M2;}
}
static int asc_mix_matches(const real *p,double av)
{
 double liquid=(1.0-av)*p[5],vapor=av*p[6],density=liquid+vapor;
 double enthalpy=(liquid*p[14]+vapor*p[15])/density;
 return fabs(p[12]-density)<=1.0e-7*fmax(density,1.0)&&
        fabs(p[13]-enthalpy)<=1.0e-7*fmax(fabs(enthalpy),1.0);
}
static int asc_preflight(ASCGraph *g,int automatic){
 int i,j,k,current=1,previous=1;
 double rl0=g->cells[5],rv0=g->cells[6];
 /* End-step explicit VOF can advance alpha^n while mixed rho/H still
  * represent alpha^(n-1), with the phase properties of the current solve.
  * Resolve the domain-wide time layer from owner storage before any write. */
 for(i=0;i<g->nlocal;i++){
  ASCLocal *l=&g->local[i];const real *p=g->cells+l->gi*ASC_CW;
  Thread *tl=THREAD_SUB_THREAD(l->t,ASC_LIQUID_INDEX);
  Thread *tv=THREAD_SUB_THREAD(l->t,ASC_VAPOR_INDEX);
  if(fabs(p[5]-rl0)>1.0e-10*rl0||fabs(p[6]-rv0)>1.0e-10*rv0)
   asc_fail("Axis cleanup requires constant phase densities.");
  if(!asc_mix_matches(p,p[4]))current=0;
  if(NNULLP(THREAD_STORAGE(tl,SV_VOF_M1))&&NNULLP(THREAD_STORAGE(tv,SV_VOF_M1))){
   double al=C_STORAGE_R(l->c,tl,SV_VOF_M1),av=C_STORAGE_R(l->c,tv,SV_VOF_M1);
   if(!asc_finite(al)||!asc_finite(av)||al<0.0||al>1.0||av<0.0||av>1.0||
      fabs(al+av-1.0)>1.0e-8||!asc_mix_matches(p,av))previous=0;
  }else previous=0;
 }
 current=asc_all_ok(current);
 previous=asc_all_ok(previous);
 if(current==previous)
  asc_fail(current?"Mixture time layer is ambiguous: current and previous VOF both match.":
                   "No single mixture time layer matches owner density/enthalpy and VOF.");
 g->mix_time_layer=previous?ASC_MIX_PREVIOUS:ASC_MIX_CURRENT;
 for(i=0;i<g->nlocal;i++)if(g->local[i].selected){
  ASCLocal *l=&g->local[i];Thread *ph[2];cell_t c=l->c;
  ph[0]=THREAD_SUB_THREAD(l->t,ASC_LIQUID_INDEX);ph[1]=THREAD_SUB_THREAD(l->t,ASC_VAPOR_INDEX);
  /* Snapshot both current and historical slots. Previous slots are checked
   * unchanged, rather than overwritten with the present vapor properties. */
  for(j=0;j<2;j++){
   for(k=0;k<4;k++){
    int sv=asc_phase_svar(k);
    if(NNULLP(THREAD_STORAGE(ph[j],sv))){
     real value=C_STORAGE_R(c,ph[j],sv);
     l->phase_present[j]|=(1u<<k);l->phase_old[j][k]=value;
     if(!asc_finite(value)||value<0.0||value>1.0)asc_fail("Invalid current/history VOF storage before patch.");
    }
   }
   if(!(l->phase_present[j]&1u))asc_fail("Both phases must have writable solve-VOF slots.");
  }
  for(k=0;k<6;k++){
   int sv=asc_mix_svar(k);
   if(NNULLP(THREAD_STORAGE(l->t,sv))){
    real value=C_STORAGE_R(c,l->t,sv);
    l->mix_present|=(1u<<k);l->mix_old[k]=value;
    if(!asc_finite(value))asc_fail("Nonfinite mixture current/history storage.");
   }
  }
  if((l->mix_present&3u)!=3u)asc_fail("Need current mixture density and enthalpy.");
 }
 if(!automatic)return asc_gate("transaction preflight: no fields modified");
 if(asc_all_ok(!asc_fault))return 1;
 if(asc_fault){
  fprintf(stderr,"[ASC AUTO SKIPPED rank=%d step=%lld] %s\n",asc_rank(),(long long)N_TIME,asc_fault_text);
  fflush(stderr);
 }
 if(asc_rank()==0)Message("[ASC AUTO SKIPPED] step=%lld candidate did not pass preflight; field kept.\n",(long long)N_TIME);
 asc_preview_valid=0;
 asc_fault=0;asc_fault_text[0]='\0';
 return 0;
}
static int asc_storage_any(Domain *d,int sv){
 Thread *t;int present=0;
 thread_loop_c(t,d)if(!PARENT_CELL_THREAD_P(t)&&NNULLP(THREAD_STORAGE(t,sv)))present=1;
 return asc_any(present);
}
static void asc_exchange(Domain *mix,int mix_time_layer){
 int i,j,k;Domain *ph[2];
 ph[0]=DOMAIN_SUB_DOMAIN(mix,ASC_LIQUID_INDEX);ph[1]=DOMAIN_SUB_DOMAIN(mix,ASC_VAPOR_INDEX);
 for(j=0;j<2;j++)for(k=0;k<2;k++){
  i=asc_phase_svar(k);if(!asc_storage_any(ph[j],i))continue;
#if RP_NODE
  EXCHANGE_SVAR_MESSAGE(ph[j],(i,SV_NULL));
#endif
 }
 if(mix_time_layer==ASC_MIX_CURRENT)for(k=0;k<2;k++){
  i=asc_mix_svar(k);if(!asc_storage_any(mix,i))continue;
#if RP_NODE
  EXCHANGE_SVAR_MESSAGE(mix,(i,SV_NULL));
#endif
 }
}
static void asc_write(ASCGraph *g,int rollback){
 int i,j,k;
 for(i=0;i<g->nlocal;i++)if(g->local[i].selected){
  ASCLocal *l=g->local+i;real *p=g->cells+l->gi*ASC_CW;Thread *ph[2];
  ph[0]=THREAD_SUB_THREAD(l->t,ASC_LIQUID_INDEX);ph[1]=THREAD_SUB_THREAD(l->t,ASC_VAPOR_INDEX);
  for(j=0;j<2;j++)for(k=0;k<2;k++)if(l->phase_present[j]&(1u<<k))
   C_STORAGE_R(l->c,ph[j],asc_phase_svar(k))=rollback?l->phase_old[j][k]:(j==0?0.0:1.0);
  if(g->mix_time_layer==ASC_MIX_CURRENT)for(k=0;k<2;k++)if(l->mix_present&(1u<<k))
   C_STORAGE_R(l->c,l->t,asc_mix_svar(k))=rollback?l->mix_old[k]:(k==0?p[6]:p[15]);
 }
}
static int asc_verify_written(ASCGraph *g){
 int i,j,k,ok=1;
 for(i=0;i<g->nlocal;i++)if(g->local[i].selected){
  ASCLocal *l=g->local+i;real *p=g->cells+l->gi*ASC_CW;Thread *ph[2];
  ph[0]=THREAD_SUB_THREAD(l->t,ASC_LIQUID_INDEX);ph[1]=THREAD_SUB_THREAD(l->t,ASC_VAPOR_INDEX);
  for(j=0;j<2;j++)for(k=0;k<4;k++)if(l->phase_present[j]&(1u<<k))
   if(C_STORAGE_R(l->c,ph[j],asc_phase_svar(k))!=(k<2?(j==0?0.0:1.0):l->phase_old[j][k]))ok=0;
  for(k=0;k<6;k++)if(l->mix_present&(1u<<k)){
   real expected=k<2&&g->mix_time_layer==ASC_MIX_CURRENT?(k==0?p[6]:p[15]):l->mix_old[k];
   if(C_STORAGE_R(l->c,l->t,asc_mix_svar(k))!=expected)ok=0;
  }
  if(C_T(l->c,l->t)!=p[7]||C_U(l->c,l->t)!=p[8]||C_V(l->c,l->t)!=p[9])ok=0;
 }
 return asc_all_ok(ok);
}
static int adc_run(int apply){
 ASCGraph g;Domain *d=Get_Domain(1);uint64_t fingerprint;int i,changed=0,result=-1;
 memset(&g,0,sizeof(g));asc_fault=0;asc_fault_text[0]='\0';
 if(!asc_collect(d,&g)||!asc_select(&g))goto done;
 fingerprint=asc_fingerprint(&g);
 for(i=0;i<g.n;i++)if(g.parent[i]>=0&&g.selected[g.parent[i]])changed++;
 if(!apply){
  asc_report(&g,"PREVIEW");asc_preview_hash=fingerprint;asc_preview_valid=1;
  if(asc_rank()==0)Message("[ASC READY] fingerprint=%016llx. Apply requires identical fields/clock; no field changed.\n",(unsigned long long)fingerprint);
  result=changed;goto done;
 }
 if(apply==1 && (!asc_preview_valid||fingerprint!=asc_preview_hash))asc_fail("Missing/stale preview. Execute axis_drop_preview again on unchanged paused fields.");
 if(!asc_gate("preview identity"))goto done;
 /* Auto path sees no intervening callback; same owner snapshot drives selection and apply. */
 if(!changed){
  if(apply==1)asc_report(&g,"APPLIED_NOOP");
  asc_preview_valid=0;result=0;goto done;
 }
 if(!asc_preflight(&g,apply==2)){
  if(apply==2)result=0; /* Preflight runs before any field write. */
  goto done;
 }
 if(asc_rank()==0)Message("[ASC HISTORY POLICY] mixture_level=%s patched_slots=%s histories_verified=unchanged; "
   "T/P/U and phase properties unchanged.\n",
   g.mix_time_layer==ASC_MIX_PREVIOUS?"VOF_M1":"VOF_CURRENT",
   g.mix_time_layer==ASC_MIX_PREVIOUS?"VOF_CURRENT":"VOF_CURRENT+MIXTURE_CURRENT");
 asc_write(&g,0);asc_exchange(d,g.mix_time_layer);
 if(!asc_verify_written(&g)){
  asc_write(&g,1);asc_exchange(d,g.mix_time_layer);asc_fail("Post-write verification failed; original written slots restored and exchanged.");
  asc_gate("transaction rollback");goto done;
 }
 asc_report(&g,"APPLIED");asc_apply_count++;asc_last_apply_time=(double)CURRENT_TIME;asc_preview_valid=0;
 result=changed;
 if(asc_rank()==0){
  if(asc_integrated_auto_running)Message("[ASC AUTO PATCH] NONPHYSICAL intervention applied; "
   "integrated accepted-End wrapper will now reprepare the next-interval RAM predictor. "
   "The separate ASC APPLIED impulse is not evaporation.\n");
  else Message("[ASC ACTION REQUIRED] Manual NONPHYSICAL intervention completed. "
   "Save ONLY to a NEW case/data pair; execute matching pmf_tanasawa_axi_resume before solving. "
   "Do not count patch-induced vapor-volume change as evaporation.\n");
 }
done:
 asc_release(&g);
 return result;
}
#endif /* !RP_HOST */

DEFINE_ON_DEMAND(axis_drop_preview)
{
#if !RP_HOST
 (void)adc_run(0);
#endif
}
DEFINE_ON_DEMAND(axis_drop_apply)
{
#if !RP_HOST
 (void)adc_run(1);
#endif
}
DEFINE_ON_DEMAND(axis_drop_status)
{
#if !RP_HOST
 if(asc_rank()==0)Message("[ASC STATUS] build=%s applications=%d last_apply_t=%.17g preview_valid=%d "
  "AUTO_HOOK_AVAILABLE=1 MANUAL_APPLY_REQUIRES_RESUME=1 UDM_WRITES=0 HEAT_RESISTANCE_CHANGED=0\n",ASC_BUILD,asc_apply_count,asc_last_apply_time,asc_preview_valid);
 asc_auto_status_line();
#endif
}


/* Integration controls are RAM only, deliberately absent from CFF history.
 * Always enable explicitly AFTER reading/preparing the intended checkpoint.
 * This is a numerical/nonphysical intervention, not an evaporation law. */
#if !RP_HOST
static int asc_auto_enabled=0;
static long long asc_auto_checked_step=-1;
static double asc_auto_checked_time=-1.0;

static void asc_after_read_reset(void)
{
 /* Read events must not access mesh storage or initiate MPI. */
 asc_auto_enabled=0;asc_auto_checked_step=-1;asc_auto_checked_time=-1.0;
 asc_integrated_auto_running=0;asc_preview_valid=0;
 asc_fault=0;asc_fault_text[0]='\0';
}
static int asc_at_accepted_boundary(void)
{
 return pm_ready&&!pm_fault&&pm_committed_step==N_TIME&&
  pm_clock_equal((double)CURRENT_TIME,pm_last_commit,(double)CURRENT_TIMESTEP);
}
static void asc_auto_status_line(void)
{
 if(asc_rank()==0)Message("[ASC AUTO STATUS] build=" ASC_BUILD " enabled=%d "
  "last_checked_step=%lld last_checked_time=%.17g default_on_load=OFF read_case_data=DISABLE "
  "history_signature=%d NONPHYSICAL_PATCH=1\n",asc_auto_enabled,asc_auto_checked_step,
  asc_auto_checked_time,(int)PM_HISTORY_SIGNATURE);
}
static void asc_after_commit(void)
{
 Domain *d;int lo=asc_all_ok(asc_auto_enabled),hi=asc_any(asc_auto_enabled),applied;
 if(!lo&&!hi)return;
 if(lo!=hi)pm_die("Axis cleanup auto flag differs across ranks.");
 if(!asc_at_accepted_boundary())pm_die("Auto cleanup requires successful accepted pm_commit at this clock.");
 if(!pm_gate("axis cleanup accepted-boundary precondition"))return;
 if(asc_auto_checked_step==N_TIME&&
    pm_clock_equal(asc_auto_checked_time,(double)CURRENT_TIME,(double)CURRENT_TIMESTEP))return;
 /* Mark before trying and disarm while executing. An interrupted/error
  * operation is never automatically repeated on another End callback. */
 asc_auto_checked_step=N_TIME;asc_auto_checked_time=(double)CURRENT_TIME;
 asc_auto_enabled=0;asc_integrated_auto_running=1;
 /* Single collection/selection and atomic preflight/write/verify: no callback
  * runs between identifying candidates and applying them. Manual mode retains
  * a separate fingerprint-protected preview and apply. */
 applied=adc_run(2);
 if(!pm_all_ok(applied>=0))pm_die("Auto cleanup transaction failed; no automatic retry.");
 if(!pm_gate("axis cleanup transaction"))return;
 if(!applied){asc_preview_valid=0;asc_integrated_auto_running=0;asc_auto_enabled=1;return;}
 if(!pm_gate("axis cleanup applied transaction"))return;
 d=Get_Domain(1);
 /* The physical interval and all persistent film ledgers were committed
  * BEFORE intervention. Refresh owner fields and RAM predictor only.
  * Do NOT free/rebuild the mesh, commit film again or publish future UDM. */
 if(!pm_collect(d,0)||!pm_gate("axis cleanup patched owner exchange"))return;
 pm_prepare_resume_bridge(d);
 if(!pm_gate("axis cleanup next-interval predictor"))return;
 pm_pair_energy();
 if(!pm_gate("axis cleanup next-interval paired heat"))return;
 if(asc_rank()==0)Message("[ASC AUTO REPREPARED] accepted_t=%.17g step=%lld cleaned_cells=%d "
  "next_interval_t=%.17g next_step=%lld. Physical ledgers/history describe the accepted "
  "PRE-intervention interval; NONPHYSICAL patch impulse is recorded separately in ASC APPLIED. "
  "RAM predictor refreshed, no future film history or future cell UDM published.\n",
  (double)CURRENT_TIME,(long long)N_TIME,applied,pm_cache_time,(long long)pm_cache_step);
 asc_integrated_auto_running=0;asc_auto_enabled=1;
}
#endif

DEFINE_ON_DEMAND(axis_drop_enable_auto)
{
#if !RP_HOST
 if(!asc_at_accepted_boundary()||asc_fault)
  pm_die("Prepare matching pmf_tanasawa_axi_start/resume at a valid accepted boundary before enabling cleanup auto.");
 if(!pm_gate("enable axis cleanup auto"))return;
 asc_auto_enabled=1;
 if(asc_rank()==0)Message("[ASC AUTO ENABLED] Future successfully accepted End callbacks only. "
  "Selection uses true-axis detached liquid cores, no halo; patch is NONPHYSICAL. "
  "Repeated End callbacks are ignored; reading case/data disables auto.\n");
 asc_auto_status_line();
#endif
}
DEFINE_ON_DEMAND(axis_drop_disable_auto)
{
#if !RP_HOST
 asc_auto_enabled=0;asc_integrated_auto_running=0;asc_preview_valid=0;
 asc_auto_status_line();
#endif
}
DEFINE_ON_DEMAND(axis_drop_auto_status)
{
#if !RP_HOST
 asc_auto_status_line();
#endif
}

DEFINE_ON_DEMAND(pmf_tanasawa_axi_wall_profile)
{
#if !RP_HOST
 pmw_report();
#endif
}

/* Read-only extra diagnostics. No change to film or flow model. */
#include "departure_watch.h"
DEFINE_EXECUTE_AT_END(departure_watch_end)
{
#if !RP_HOST
    departure_watch_emit();
#endif
}
DEFINE_ON_DEMAND(departure_watch_snapshot)
{
#if !RP_HOST
    departure_watch_emit();
#endif
}
