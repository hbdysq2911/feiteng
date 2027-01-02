#include "r1_config.h"
#define PM_RELEASE_BUILD "R1_D3_2mm_CV4"
#define PM_GEOMETRY 3
#define PM_MODEL_KIND 3
#define PM_CONFIG_CONFIRMED 1
#define PM_WALL_COUNT 3
static const int pm_wall_ids[PM_WALL_COUNT]={35,38,39};
static const int pm_shadow_ids[PM_WALL_COUNT]={4,3,2};
#define PM_PIT_COUNT 2
static const int pm_pit_zone_ids[PM_PIT_COUNT]={179,152};
#define PM_LIQUID_INDEX 0
#define PM_VAPOR_INDEX 1
#define PM_UDM_COUNT 72
#ifndef PM_MACRO_CLOSURE
#define PM_MACRO_CLOSURE 2 /* 0 mechanics control, 1 Stefan, 2 Tanasawa/heat */
#endif
#ifndef PM_MACRO_TSAT_PRESSURE
#define PM_MACRO_TSAT_PRESSURE 0 /* 1 pure-vapour side absolute pressure */
#endif
#define PM_IH_OUTLET 40
#define PM_IH_CUT_MIN 1.0e-6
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
#define PM_HISTORY_SIGNATURE R1_SIGNATURE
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
#define PM_TEMP_DEADBAND 0.0 /* retired metadata, no temperature gate */
/* Legacy startup-report metadata. The new thermal closure is passed to
 * Fluent at full value and never clocks an artificial ramp. */
#ifndef PM_STARTUP_RAMP_S
#define PM_STARTUP_RAMP_S 0.0
#endif
/* Fluent N_TIME is written exactly into a double-precision wall UDM. */
#define PM_MAX_EXACT_SAVED_STEP 9007199254740991LL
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
#if PM_MACRO_CLOSURE != 2 || !PM_FILM_ENABLED || PM_MACRO_TSAT_PRESSURE || PM_TSAT_MODE != 1
#error "B6 requires cell Tanasawa + film, constant saturation temperature."
#endif
#define PM_REPORT_EVERY 100
#define PM_HEAT_BALANCE_REL_TOL 1.0e-3
/* W for axi/full ring and3D; W/m for planar. */
#define PM_HEAT_BALANCE_ABS_TOL 1.0e-8
#define PM_GEOM_TOL 1.0e-10
#define PM_MAX_CELLS 1400000
#define PM_MAX_WALL_FACES 50000
#define PM_MAX_NEIGHBORS 64
/* Diagnostic T gradient may be skipped for non-IHF models. IHF always
 * computes the physical T gradient, even if this diagnostic switch is0. */
#ifndef PM_DIAGNOSTIC_T_GRAD
#define PM_DIAGNOSTIC_T_GRAD 1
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
 double cv_area; int cv_checked;
 double macro,ml,mlraw,factor,co,energy,area;
 double energy_diag,energy_Tref;
 double film_factor,ih_pos,ih_neg;
 int ih_npolygon,ih_outlet,ih_node_offset,ih_node_count,film_vap_seen;
 double xyz[4][3];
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
enum {PM_CN=16,PM_CO=17,PM_CXY=18,PM_CW=PM_CXY+12,
      PM_EW=8,PM_FHDR=16,PM_FW=PM_FHDR+PM_UDM_COUNT-20};
static PMCell *pm_cells=NULL;
/* These lists are local to a mesh epoch. Both use the original ascending
 * cell order, including for the heat balance and limiter reductions. */
static int *pm_heat_cells=NULL,pm_heat_count=0;
/* AMR2. Ordered union of all owners local to this rank and all wall cells.
 * Reference heat and the complete ordered nonzero heat sum are replicated.
 * Non-wall heat coefficients are calloc zero and never assigned. Their
 * finite temperature check, diagnostic UDMs and callbacks use the owner.
 * All wall film sources stay replicated for ghost inspection and tracing. */
static int *cv_output=NULL,cv_nout=0,cv_nfluid=0;
static int cv_list_valid=0;
static int *pm_source_cells=NULL,pm_source_count=0;
static unsigned char *pm_source_mask=NULL;
static PMFace *pm_faces=NULL;
static PMLocalCell *pm_lc=NULL;
static PMLocalFace *pm_lf=NULL;
static int *pm_neighbors=NULL,*pm_queue=NULL;
static real *pm_saved_edges=NULL;

enum PMMacroVariant {PM_CLOSURE_PROBES,PM_CLOSURE_LEE,PM_CLOSURE_LOCAL_TANA,PM_CLOSURE_LOCAL_STEFAN};
static enum PMMacroVariant pm_macro_variant=PM_CLOSURE_LOCAL_TANA;
typedef struct {
 PMIHSegment s;
 PMIHPoint normal;
 int end[2][2],host,other,liq,vap,vap_extended,local_offset,local_count;
 double dl,dv;
} PMIHPatch;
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
static void pm_physics_update(Domain *d,double when,PMCounter step,double dt,int split);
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
  PM_INTERFACE_GRAD_MIN,PM_TEMP_DEADBAND,PM_STARTUP_RAMP_S,PM_HISTORY_SIGNATURE,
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
    !pm_finite(PM_SIGMA)||PM_SIGMA<=0.0||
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
  PM_ALPHA_MIN,PM_ALPHA_MAX,PM_INTERFACE_GRAD_MIN,PM_TEMP_DEADBAND,PM_STARTUP_RAMP_S,PM_HISTORY_SIGNATURE,
  PM_WET_ALPHA_V_MAX,PM_SWEEP_ALPHA_V,PM_REWET_STEPS,PM_MIN_SWEEP_ALPHA_CHANGE,
  PM_MIN_TANGENT_GRAD,PM_CA_MIN,PM_CA_MAX,PM_DRY_DELTA,
  PM_WALL_NORMAL_COS_MIN,PM_MIN_CURVATURE_RADIUS_IN_H,PM_MAX_LOCAL_RM,
  PM_MIN_NORMAL_DISTANCE_RATIO,PM_FILM_ENABLED,PM_WALL_COUNT,PM_PIT_COUNT,
  PM_MACRO_CLOSURE,PM_MACRO_TSAT_PRESSURE,PM_IH_CUT_MIN,
  PM_LIQUID_INDEX,PM_VAPOR_INDEX,R1_PITCH_M};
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
static int cv_assembly=0,cv_iter[3]={-1,-1,-1};
static void cv_invalidate(void){
 cv_assembly=0;cv_iter[0]=cv_iter[1]=cv_iter[2]=-1;
}
static void pm_invalidate_runtime(void)
{
 cv_invalidate();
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
static void cv3_release(void);
static void pm_free_mesh(void)
{
 cv3_release();
 free(cv_output);cv_output=NULL;cv_nout=cv_nfluid=0;
 free(pm_heat_cells);pm_heat_cells=NULL;pm_heat_count=0;
 free(pm_source_cells);pm_source_cells=NULL;pm_source_count=0;cv_list_valid=0;
 free(pm_source_mask);pm_source_mask=NULL;

 pm_fast_release();
 free(pm_cells);free(pm_faces);free(pm_neighbors);free(pm_queue);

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

/* AMR2 exact allgatherv. Rank-major offsets are the validated owner
 * permutation. No reductions on physical fields, no second global buffer.
 * The flag can also be set to 0 for a reference timing build. */
#ifndef PM_AMR2_EXCHANGE
#define PM_AMR2_EXCHANGE 1
#endif
static double amr2_exchange_s[2]={0.,0.},amr2_payload_mb[2]={0.,0.};
static long long amr2_exchange_n[2]={0,0},amr2_unchanged=0;
#if RP_NODE && PM_AMR2_EXCHANGE
/* Rounds contain disjoint pairs. Lower rank sends first. Neither side
 * needs asynchronous progress or buffering. Endpoints of empty blocks
 * are identical on both partners, so both skip the same zero message. */
static void amr2_swap_block(real *buf,int me,int partner,int lo,int hi,
                            int other_lo,int other_hi,int tag)
{
 int ns=hi-lo,nr=other_hi-other_lo;
 if(me<partner){
  if(ns)PRF_CSEND_REAL(partner,buf+lo,ns,tag);
  if(nr)PRF_CRECV_REAL(partner,buf+other_lo,nr,tag);
 }else{
  if(nr)PRF_CRECV_REAL(partner,buf+other_lo,nr,tag);
  if(ns)PRF_CSEND_REAL(partner,buf+lo,ns,tag);
 }
}
static void amr2_allgatherv(real *out,const real *local,const int *off,
                            int total,int rank,int size,int tag)
{
 int g=size,phase,base,j,peer,lo,hi,stride,other,e1,e2;
 lo=off[rank];hi=(rank+1<size)?off[rank+1]:total;
 if(hi>lo)memcpy(out+lo,local,(size_t)(hi-lo)*sizeof(real));
 /* size = odd group length g times a power of two. Each pair in the
  * same group meets once, at phase (local_rank_a + local_rank_b) % g. */
 while((g&1)==0)g/=2;
 base=(rank/g)*g;
 if(g>1)for(phase=0;phase<g;phase++){
  j=phase-(rank-base);
  if(j<0)j+=g;
  peer=base+j;
  if(peer!=rank){
   e2=(peer+1<size)?off[peer+1]:total;
   amr2_swap_block(out,rank,peer,lo,hi,off[peer],e2,tag);
  }
 }
 /* At this point rank owns a complete g-rank contiguous block. Each
  * round exchanges the known block with the adjacent partner group. */
 for(stride=g;stride<size;stride*=2){
  base=(rank/stride)*stride;
  other=((rank/stride)^1)*stride;
  peer=other+(rank-base);
  e1=(base+stride<size)?off[base+stride]:total;
  e2=(other+stride<size)?off[other+stride]:total;
  amr2_swap_block(out,rank,peer,off[base],e1,off[other],e2,tag);
 }
}
#endif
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
 {
 double amr2_start=pm_fast_clock();
#if RP_NODE && PM_AMR2_EXCHANGE
 /* After caps, overflow and allocation gates, reuse the counts vector
  * as offsets in real elements. Final prefix sum is <= INT_MAX. */
 off=0;
 for(r=0;r<nn;r++){k=counts[r]*width;counts[r]=off;off+=k;}
 amr2_allgatherv(all,local,counts,off,rank,nn,5612);
#else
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
#endif
 amr2_exchange_s[1]+=pm_fast_clock()-amr2_start;
 amr2_payload_mb[1]+=(double)(*total)*width*sizeof(real)/1.e6;
 amr2_exchange_n[1]++;
 }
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
 const int order[PM_EW]={0,1,2,6,3,4,5,7};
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
/* Repack owned geometry each synchronized call: fixed topology, ownership,
 * conformality and exact key invariants are checked, not silently assumed. */
/* pm_facetcmp sorts (zone,x,y,z). Discard only intervals whose
   x distance alone fails the existing squared-distance predicate. */
static int cv_shadow_lower(const real *af,int n,int zone,double x)
{
 int lo=0,hi=n;
 while(lo<hi){
  int mid=lo+(hi-lo)/2;
  const real *b=af+mid*PM_FW;
  double dx=x-b[1];
  if(b[0]<zone||(b[0]==zone&&dx>0.&&dx*dx>PM_GEOM_TOL*PM_GEOM_TOL))lo=mid+1;
  else hi=mid;
 }
 return lo;
}
/* AMR2. Each wall is a sorted run produced by pm_facetcmp. Use the
 * same squared test as the final predicate, including endpoints. Never
 * subtract tolerance to form a potentially rounded coordinate bound. */
static int cv_face_lo(int start,int end,double x,double limit2)
{
 while(start<end){
  int mid=start+(end-start)/2;double dx=x-pm_faces[mid].x;
  if(dx>0.0&&dx*dx>limit2)start=mid+1;else end=mid;
 }
 return start;
}
static int cv_starts[PM_WALL_COUNT+1];
static int cv_face_runs(void)
{
 int i,n=0;
 for(i=0;i<pm_nf;i++){
  if(!i||pm_faces[i-1].wall!=pm_faces[i].wall){
   if(n>=PM_WALL_COUNT)return 0;
   cv_starts[n++]=i;
  }else if(pm_faces[i-1].x>pm_faces[i].x)return 0;
 }
 cv_starts[n]=pm_nf;
 return n==PM_WALL_COUNT;
}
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
     /* AMR2 3D graph has no 2D edge endpoints. */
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
     v[7]=C_VOF(c,tv);v[8]=C_R(c,tl);v[9]=C_R(c,tv);v[10]=C_K_L(c,tl);
     v[11]=C_K_L(c,tv);v[12]=C_MU_L(c,tl);v[13]=C_P(c,t)+pm_operating_pressure;
    }
   }
   if(FLUID_THREAD_P(t)){
    if(C_NNODES(c,t)!=4)pm_die("R1 3D cut requires tetrahedra, including after mesh adaptation.");
    else{
     v[PM_CN]=4;
     for(n=0;n<4;n++){Node *nd=C_NODE(c,t,n);
      for(s=0;s<3;s++)v[PM_CXY+3*n+s]=NODE_COORD(nd)[s];}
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
   v[13]=v[14]=v[15]=0.;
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
  cv_output=(int*)malloc((size_t)gc*sizeof(*cv_output));
  if(!cv_output)pm_die("AMR2 diagnostic index allocation failed.");
  pm_heat_cells=(int*)calloc((size_t)gc,sizeof(*pm_heat_cells));
  pm_source_cells=(int*)calloc((size_t)fc,sizeof(*pm_source_cells));
  pm_source_mask=(unsigned char*)calloc((size_t)fc,sizeof(*pm_source_mask));
  if(!pm_heat_cells||!pm_source_cells||!pm_source_mask)pm_die("Unable to allocate source work lists.");
  pm_faces=(PMFace*)calloc((size_t)pm_nf,sizeof(PMFace));
  pm_queue=(int*)calloc((size_t)fc,sizeof(int));
  pm_neighbors=(int*)calloc((size_t)(ge?ge:1),sizeof(int));
  pm_saved_edges=(real*)calloc((size_t)(ge?ge:1)*PM_EW,sizeof(real));

  if(!pm_cells||!pm_faces||!pm_queue||!pm_neighbors||!pm_saved_edges)pm_die("Global graph allocation failed.");
 }else if(gc!=pm_nt||fc!=pm_nc||ge!=pm_ne||gf!=2*pm_nf)pm_die("Global geometry count changed.");
 if(!pm_gate("global geometry allocation"))goto done;
 for(i=0;i<gc;i++){
  PMCell *p=&pm_cells[i];v=ac+i*PM_CW;
  if(build){p->fluid=v[0]==0.0;p->zone=(int)v[1];p->x=v[2];p->y=v[3];p->z=v[15];p->V=v[4];p->h=v[5];p->first=-1;}
  else if(p->zone!=(int)v[1]||p->x!=v[2]||p->y!=v[3]||p->z!=v[15]||p->V!=v[4]||p->h!=v[5])pm_die("Fixed cell geometry/key changed.");
  if(build){
   p->owner=(int)v[14];
   if(p->fluid){
    if((int)v[PM_CN]!=4)pm_die("Incomplete tetrahedron");
    for(n=0;n<4;n++)for(s=0;s<3;s++)p->xyz[n][s]=v[PM_CXY+3*n+s];
   }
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
  for(j=cv_shadow_lower(af,gf,pm_shadow_ids[pair],v[1]);j<gf;j++){
   real *b=af+j*PM_FW;
   dx=v[1]-b[1];
   if(b[0]!=pm_shadow_ids[pair]||(dx<0.&&dx*dx>PM_GEOM_TOL*PM_GEOM_TOL))break;
   if(b[6]!=1.0)continue;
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
  for(i=0;i<pm_nt;i++){
   PMCell *p=&pm_cells[i];
   if(p->heat_required)pm_heat_cells[pm_heat_count++]=i;
   if(p->heat_required||p->owner==pm_rank()){
    cv_output[cv_nout++]=i;
    if(p->fluid)cv_nfluid++;
   }
   if(p->fluid){
    p->factor=1.0;
    if(p->heat_required)pm_source_cells[pm_source_count++]=i;
   }
  }
  for(i=0;i<pm_nlc;i++){
   pm_lc[i].gi=pm_index(pm_lc[i].c,pm_lc[i].t);
   if(pm_lc[i].gi<0)pm_die("Local owned cell is absent from global geometry.");
  }
  if(!cv_face_runs()){pm_die("Unexpected wall order in sorted global graph.");goto done;}
  for(i=0;i<pm_nlf;i++){
   int run;PMLocalFace *l=&pm_lf[i];F_CENTROID(x,l->f,l->t);match=0;l->gi=-1;
   for(run=0;run<PM_WALL_COUNT;run++){
    int start=cv_starts[run],end=cv_starts[run+1];PMFace *first=&pm_faces[start];
    if(THREAD_ID(l->t)!=(l->solid?first->shadow:first->wall))continue;
    for(j=cv_face_lo(start,end,x[0],PM_GEOM_TOL*PM_GEOM_TOL);j<end;j++){
     PMFace *w=&pm_faces[j];dx=x[0]-w->x;
     if(dx<0.0&&dx*dx>PM_GEOM_TOL*PM_GEOM_TOL)break;
     dy=x[1]-w->y;dz=PM_Z(x)-w->z;
     if(THREAD_ID(l->t)==(l->solid?w->shadow:w->wall)&&dx*dx+dy*dy+dz*dz<=PM_GEOM_TOL*PM_GEOM_TOL){l->gi=j;match++;}
    }
   }
   if(match!=1)pm_die("Local selected face key is ambiguous.");
  }
 }
done:
 free(lc);free(le);free(lf);free(ac);free(ae);free(af);
 /* Local owner/wall failures must not strand other ranks inside fast setup. */
 return pm_gate("global owner and wall map completion");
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
 amr2_exchange_s[0]=amr2_exchange_s[1]=0.;
 amr2_payload_mb[0]=amr2_payload_mb[1]=0.;
 amr2_unchanged=0;
 amr2_exchange_n[0]=amr2_exchange_n[1]=0;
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
 Message("[AMR2 EXACT] alpha_unchanged=%lld\n",amr2_unchanged);
 Message("[AMR2 COMM] grouped=%d rank0 dynamic_calls=%lld dynamic_s=%.9g dynamic_replica_MB=%.9g setup_calls=%lld setup_s=%.9g setup_replica_MB=%.9g\n",
  PM_AMR2_EXCHANGE,amr2_exchange_n[0],amr2_exchange_s[0],amr2_payload_mb[0],
  amr2_exchange_n[1],amr2_exchange_s[1],amr2_payload_mb[1]);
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
static long long cv_compact=0,cv_full=0;
static int pm_collect_fast_fields(Domain *d,int sparse)
{
 int dirty=0,compact=0,alpha_changed=0;real *sendbuf=pm_fast_local;
 int i=0,k=0,s,r,pos=0,rank=pm_rank(),nr=pm_ranks();
#if RP_NODE && !PM_AMR2_EXCHANGE && PM_FAST_TREE_BCAST
 int n;
#endif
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
    /* Owner compares the current double with the last synchronized value.
     * Even sign-of-zero differences take the original full-alpha path. */
    if(!alpha_changed&&memcmp(v+1,&p->av,sizeof(double))!=0)alpha_changed=1;
    if(v[2]!=p->rl||v[3]!=p->rv||v[4]!=p->kl||v[5]!=p->kv||v[6]!=p->mu||v[8]!=p->Ts)dirty=1;
    /* Owners still validate all current fields. Pure non-wall cells need
     * only T, alpha and pressure on the other partitions. */
    if(sparse&&!p->heat_required&&(v[1]<=PM_ALPHA_MIN||v[1]>=PM_ALPHA_MAX)){
     v[2]=v[7];pos+=3;
    }else pos+=9;
   }else{
    v[1]=C_K_L(c,t);
    if(!pm_finite(v[0])||!pm_finite(v[1])||v[1]<=0.0)
     pm_die("FAST invalid solid field.");
    if(v[1]!=p->kl)dirty=1;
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
  * Zero-owner ranks still participate in all gates and exchanges. */
 if(!pm_gate("FAST owner packing / geometry / history"))return 0;
 /* Global integer minimum. 0 full, 1 T/a/P, 2 exact unchanged VOF.
  * Every physical owner is checked. Rebuild reseeds p->av for every rank. */
 if(!sparse)compact=pm_all_ok(dirty?0:(alpha_changed?1:2));
 if(compact==2)amr2_unchanged++;
 if(compact){
  int j=0,src=0,dst=0;
  /* Stable forward compression. Neither 9->3 nor 2->1 can overtake unread data. */
  for(j=0;j<pm_nlc;j++){
   int fluid=pm_cells[pm_lc[j].gi].fluid;
   real *from=pm_fast_local+src;
   const real temp=from[0],av=fluid?from[1]:0.,pressure=fluid?from[7]:0.;
   sendbuf[dst++]=temp;
   if(fluid){if(compact==1)sendbuf[dst++]=av;sendbuf[dst++]=pressure;}
   src+=fluid?9:2;
  }
  total=0;
  for(r=0;r<nr;r++){
   int nf=(pm_fast_sizes[r]-2*pm_fast_counts[r])/7;
   offset[r]=total;count[r]=pm_fast_counts[r]+(compact==2?1:2)*nf;total+=count[r];
  }
  if(!pm_all_ok(src==pm_fast_sizes[rank]&&dst==count[rank]&&total<=pm_fast_total)){
   pm_die("A2 field size inconsistency");return 0;
  }
  cv_compact++;
 }else if(sparse){
  memset(count,0,sizeof(count));
  count[rank]=pos;
#if RP_NODE
  PRF_GISUM(count,nr,scratch);
#endif
  total=0;
  for(r=0;r<nr;r++){offset[r]=total;total+=count[r];}
 }else{
  cv_full++;memcpy(count,pm_fast_sizes,sizeof(count));
  memcpy(offset,pm_fast_offsets,sizeof(offset));
  total=pm_fast_total;
 }
 {
 double amr2_start=pm_fast_clock();
#if RP_NODE && PM_AMR2_EXCHANGE
 amr2_allgatherv(pm_fast_global,sendbuf,offset,total,rank,nr,5670);
#else
#if RP_NODE
 if(rank==0){
  if(count[0])memcpy(pm_fast_global,sendbuf,(size_t)count[0]*sizeof(real));
  for(r=1;r<nr;r++)if(count[r])
   PRF_CRECV_REAL(r,pm_fast_global+offset[r],count[r],5670);
 }else if(count[rank])
  PRF_CSEND_REAL(0,sendbuf,count[rank],5670);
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
 memcpy(pm_fast_global,sendbuf,(size_t)total*sizeof(real));
#endif
#endif
 amr2_exchange_s[0]+=pm_fast_clock()-amr2_start;
 amr2_payload_mb[0]+=(double)total*sizeof(real)/1.e6;
 amr2_exchange_n[0]++;
 }

 pos=0;
 for(i=0;i<pm_nt;i++){
  PMCell *p=&pm_cells[pm_fast_order[i]];v=pm_fast_global+pos;
  p->T=v[0];
  if(compact){
   if(p->fluid){
    if(compact==2)p->p=v[1];
    else{p->av=pm_clip(v[1],0.0,1.0);p->p=v[2];}
   }
   pos+=p->fluid?(compact==2?2:3):1;continue;
  }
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
 /* Only these cells occur as ci or si, even at multi-face corners.
  * All other energy coefficients remain at their calloc zero. */
 for(i=0;i<pm_heat_count;i++){
  PMCell *p=&pm_cells[pm_heat_cells[i]];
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
  PMCell *p=&pm_cells[pm_heat_cells[i]];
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
 for(i=0;i<cv_nout;i++){
  PMCell *p=&pm_cells[cv_output[i]];double change=p->T-p->energy_Tref;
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
static void pm_update(Domain *d)
{
 int i,used=0,view,retime;
 double stamp,when=(double)CURRENT_TIME,dt=(double)CURRENT_TIMESTEP;
 PMCounter step=N_TIME;
 if(!pm_gate("previous callback status"))return;
 if(!pm_ready)pm_die("Execute matching tana_dp3_start/resume before iteration.");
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
  if(!pm_all_ok(view>0))pm_die("Preflight/first Adjust outside prepared interval; set dt before tana_dp3_resume. Reload data after a failed step.");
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
  for(i=0;i<pm_nlc;i++)pm_cells[pm_lc[i].gi].heat_seen=pm_cells[pm_lc[i].gi].transfer_seen=0;
  pm_seen_step=N_TIME;pm_seen_time=(double)CURRENT_TIME;
 }
 stamp=pm_fast_clock();
 if(pm_bridge_locked)pm_refresh_bridge_heat();
 else pm_physics_update(d,(double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP,1);
 pm_perf.physics+=pm_fast_clock()-stamp;
 if(!pm_gate("Adjust physics"))return;
 stamp=pm_fast_clock();pm_pair_energy();pm_perf.pair+=pm_fast_clock()-stamp;
 if(!pm_gate("Adjust paired heat"))return;
 pm_adjust_step=N_TIME;
 /* The source callbacks read pm_cells through the validated UDM20 index
  * installed by start/resume. Publish the complete UDM set at commit. */
}
static void pm_start(Domain *d,int resume)
{
 if(pm_rank()==0)Message("[AMR2 all 150ns] PREPARE_ENTRY build=%s file=%s compiled=%s %s geometry=%d model=%d mode=%s current_time=%.17g step=%lld dt=%.17g iter=%lld\n",
  PM_RELEASE_BUILD,__FILE__,__DATE__,__TIME__,PM_GEOMETRY,PM_MODEL_KIND,resume?"RESUME":"START",(double)CURRENT_TIME,(long long)N_TIME,(double)CURRENT_TIMESTEP,(long long)N_ITER);
 pm_fault=0;pm_fault_text[0]='\0';
 if(!resume&&fabs(CURRENT_TIME-.1)>1.e-10)pm_die("Fresh R1 start requires the 100 ms preheat checkpoint.");
 if(!PM_CONFIG_CONFIRMED)pm_die("3D CONFIG NOT CONFIRMED: edit wall/shadow/pit IDs then set PM_CONFIG_CONFIRMED=1.");
 if(!pm_gate("configuration confirmation"))return;
 pm_free_mesh();
 if(!pm_collect(d,1)||!pm_gate("start/resume exchange"))return;
 pm_validate_config();
 if(!pm_gate("tetrahedral configuration / seed region"))return;
 pm_prepare_geometry();if(!pm_gate("fixed geometry stencils"))return;
 if(!pm_prepare_property_cache())pm_die("Invalid reference-property cache inputs.");
 if(!pm_gate("reference property preparation"))return;
 pm_ready=1;pm_physics_start(d,resume);
 if(!pm_gate("start/resume physics"))return;
 pm_prepare_resume_bridge(d);
 if(!pm_gate("next-interval predictor"))return;
 pm_pair_energy();if(!pm_gate("start/resume heat"))return;pm_publish(1,0);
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
 if(!pm_ready||!pm_cache_valid)reason="not-prepared: run tana_dp3_resume after reading data";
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
static int pm_amr_interpolating=0,pm_amr_source_queries=0;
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
 if(!cv_assembly||cv_iter[0]!=N_ITER||!pm_cache_valid||pm_fault){
  if(!pm_require_cache("mass"))return 0.0;
  if(cv_assembly)cv_iter[0]=N_ITER;
 }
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
 if(!cv_assembly||cv_iter[1]!=N_ITER||!pm_cache_valid||pm_fault){
  if(!pm_require_cache("energy"))return 0.0;
  if(cv_assembly)cv_iter[1]=N_ITER;
 }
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
static int pm_accepted_trace_enabled=0;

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
  pm_die("No matching Adjust assembled this interval; check the tana_dp3_update hook.");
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
  for(k=0;k<PM_WALL_COUNT&&p->smooth;k++){
   int end=cv_starts[k+1];
   for(j=cv_face_lo(cv_starts[k],end,p->x,limit*limit);j<end;j++){
    PMFace *v=&pm_faces[j];double dx=v->x-p->x,dy=v->y-p->y,dz=v->z-p->z;
    if(dx>0.0&&dx*dx>limit*limit)break;
    if(dx*dx+dy*dy+dz*dz<limit*limit&&p->nx*v->nx+p->ny*v->ny+p->nz*v->nz<PM_WALL_NORMAL_COS_MIN){p->smooth=0;break;}
   }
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
static void pm_geometry_fields(int diagnostics)
{
 int i,n,j,k,head=0,tail=0,alpha_hit=0;double g[3];
#if PM_CACHE_ALPHA_GEOMETRY
 alpha_hit=pm_alpha_geometry_matches();
 pm_alpha_geometry_valid=0;
#endif
 if(alpha_hit)pm_perf.alpha_geometry_hits+=1.0;
 else {pm_perf.alpha_geometry_misses+=1.0;cv_list_valid=0;}
 /* Owner diagnostics only. T never enters the alpha gradient or BFS.
  * All neighbour temperatures are still synchronized by owner exchange. */
#if PM_DIAGNOSTIC_T_GRAD || PM_MODEL_KIND == 2
 if(diagnostics)for(n=0;n<cv_nfluid;n++){
  PMCell *p=&pm_cells[cv_output[n]];
  pm_gradient(cv_output[n],1,g);p->tx=g[0];p->ty=g[1];p->tz=g[2];
 }
#endif
#if PM_CACHE_ALPHA_GEOMETRY
 if(alpha_hit){pm_alpha_geometry_valid=1;return;}
#endif
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  if(!alpha_hit){p->cv_area=0.;p->cv_checked=0;pm_gradient(i,0,g);p->gx=g[0];p->gy=g[1];p->gz=g[2];}

  p->ga=sqrt(p->gx*p->gx+p->gy*p->gy+p->gz*p->gz);
  p->nx=p->ga>1.0?p->gx/p->ga:0.0;p->ny=p->ga>1.0?p->gy/p->ga:0.0;p->nz=p->ga>1.0?p->gz/p->ga:0.0;
  p->kappa=0.0;p->connected=0;p->normal_ok=0;memset(p->normal_grad,0,sizeof(p->normal_grad));
  if(p->av>PM_ALPHA_MIN&&pm_seed_cell(p->zone)){p->connected=1;pm_queue[tail++]=i;}
 }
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
  PMCell *p=&pm_cells[i];if(p->ga<1.)continue; /* All normal stencils reject this centre. */
  p->normal_ok=1;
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
/* PLIC evaluated locally in mixed cells. Film birth also requires pit connectivity. */
#include "cuts.h"
static const char *pm_closure_name(void){return "local_tanasawa";}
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

static int pm_ih_evaluate(double dt,int split)
{
 int i,k;
 pm_ih_heat_W=pm_ih_shadow_area=pm_ih_limited_kg_s=0.0;
 memset(&pm_closure_audit,0,sizeof(pm_closure_audit));
 /* Clear the previous support before reconstruction can replace the list.
  * Cells leaving it return to zero sources. */
 for(i=0;i<pm_source_count;i++){
  PMCell *p=&pm_cells[pm_source_cells[i]];
  p->macro=p->ih_pos=p->ih_neg=0.0;
  p->factor=1.0;p->co=0.0;
  p->udm[PC_MAC_CONSTITUTIVE]=p->udm[PC_MAC_RAW]=0.0;
  for(k=PC_IH_GEOM;k<=PC_IH_ERROR;k++)p->udm[k]=0.0;
 }
 if(PM_MACRO_CLOSURE==0)return 1;
 pm_geometry_fields(0);
 {
  int ready=pm_ih_reconstruct();
  if(split){
   if(!pm_all_ok(ready&&!pm_fault)){pm_die("Area reconstruction precondition failed.");return 0;}
   if(!cv3_exchange())return 0;
  }else if(!ready)return 0;
 }
 if(!pm_ih_evaluate_cell(dt,split))return 0;
 for(i=0;i<pm_source_count;i++){
  PMCell *p=&pm_cells[pm_source_cells[i]];
  if(p->udm[PC_IH_ACTIVE]>0.0)
   for(k=PC_IH_TI;k<=PC_IH_TSAT;k++)p->udm[k]/=p->udm[PC_IH_ACTIVE];
 }
 return 1;
}

static void pm_physics_update(Domain *d,double when,PMCounter step,double dt,int split)
{
 int i;double ks,Ts,kf;
 (void)d;
 if(split){
  int valid=Data_Valid_P()&&pm_ready&&pm_next_interval(when,step,dt)
   &&ml_plan_matches((long long)step,when,dt)&&pm_finite(pm_last_commit-pm_seed_time)&&pm_last_commit>=pm_seed_time;
  if(!pm_all_ok(valid)){pm_die("Unsynchronized state before split area.");return;}
 }else{
 if(!Data_Valid_P())return;
 if(!pm_ready||!pm_next_interval(when,step,dt)||!ml_plan_matches((long long)step,when,dt)){
  pm_die("Missing frozen film exchange plan for this physical interval.");return;
 }
 if(!pm_finite(pm_last_commit-pm_seed_time)||pm_last_commit<pm_seed_time){pm_die("Invalid saved seed age.");return;}
 }
 /* Capture the same iteration's pressure and Tsat before the end-step
  * owner exchange. The frozen first interval can refresh only energy. */
 for(i=0;i<cv_nout;i++){
  PMCell *p=&pm_cells[cv_output[i]];
  p->energy_Tref=p->T;
  if(p->fluid){p->udm[PC_PABS]=p->p;p->udm[PC_TSAT]=p->Ts;}
 }
 if(!pm_ih_evaluate(dt,split))return;
 pm_cache_step=step;pm_cache_time=when;pm_cache_dt=dt;
 for(i=0;i<pm_source_count;i++){
  PMCell *p=&pm_cells[pm_source_cells[i]];
  p->udm[PC_AOV]=p->udm[PC_DELTA]=p->udm[PC_TW]=0.0;
  p->udm[PC_TRIAL]=p->udm[PC_BIRTHS]=p->udm[57]=0.0;
  p->udm[PC_MAC_CONSTITUTIVE]=p->macro;
  p->udm[PC_MAC_RAW]=p->macro;
  /* Energy accesses these two film fields during assembly. */
  p->udm[PC_ML]=p->ml;p->udm[55]=p->ml;
  /* Source Co is recorded for the external time-step controller only. */
  p->co=(p->ih_pos+p->ih_neg+p->mlraw)*dt/pm_min(p->rl,p->rv);
  p->factor=1.0;
  if(!pm_finite(p->co)||!pm_finite(p->macro)||p->co<0.0){
   pm_die("Invalid unscaled sources.");return;
  }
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

/* Materialize output-only fields once, before the film planner advances
 * to the next interval. The saved values refer to the last Adjust. */
static void pm_complete_diagnostics(void)
{
 int i;
#if PM_TSAT_MODE == 1
 const double fixed_rhov=pm_reference_rhov(PM_TSAT_CONST);
#endif
 for(i=0;i<cv_nfluid;i++){
  PMCell *p=&pm_cells[cv_output[i]];
  p->udm[PC_STARTUP_FACTOR]=1.0;
  p->udm[PC_SEED_AGE]=pm_cache_time-pm_seed_time;
  p->udm[PC_MAC]=p->macro;p->udm[PC_ML_RAW]=p->mlraw;
  p->udm[PC_ML]=p->ml;p->udm[PC_TOTAL]=p->macro+p->ml;
  p->udm[PC_LIMIT]=p->factor;p->udm[PC_CO]=p->co;
  p->udm[PC_QML]=p->ml*PM_HFG;
  p->udm[PC_TIME]=pm_cache_time;
#if PM_TSAT_MODE == 1
  p->udm[PC_RHOV_SAT]=fixed_rhov;
#else
  p->udm[PC_RHOV_SAT]=pm_reference_rhov(p->udm[PC_TSAT]);
#endif
  p->udm[54]=0.0;p->udm[55]=p->ml;
  p->udm[56]=p->film_factor;
  p->udm[PC_STATUS]=(p->mlraw>0.0?2.0:1.0)+(p->factor<0.999999?10.0:0.0);
 }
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
 pm_last_commit=now;pm_seed_time=seed;pm_committed_step=N_TIME;pm_geometry_fields(1);
 for(i=0;i<cv_nfluid;i++)pm_store_geometry_diagnostics(&pm_cells[cv_output[i]]);
 if(pm_rank()==0)Message("[PM STARTUP] seed_t=%.17g accepted_age_s=%.17g ramp_s=%.17g; scope=signed_macro_Tanasawa diagnostics=cell_UDM58_60 epoch=face_UDM47_48\n",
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
 pm_physics_update(d,target,(PMCounter)N_TIME+1,dt,0);
 pm_seen_step=(PMCounter)N_TIME+1;pm_seen_time=target;
 for(i=0;i<pm_nlc;i++)pm_cells[pm_lc[i].gi].heat_seen=pm_cells[pm_lc[i].gi].transfer_seen=0;
}
static void pm_refresh_bridge_heat(void)
{
 int i;double ks,Ts,kf;
 if(!pm_clock_equal((double)CURRENT_TIME,pm_cache_time,pm_cache_dt)||
    N_TIME!=pm_cache_step||!pm_dt_equal((double)CURRENT_TIMESTEP,pm_cache_dt)){
  pm_die("Frozen restart predictor cannot cross a physical interval or dt change.");return;
 }
 for(i=0;i<cv_nout;i++){PMCell *p=&pm_cells[cv_output[i]];p->energy_Tref=p->T;}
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
   closure_error=pm_max(closure_error,fabs(p->udm[PC_IH_ERROR]));
  }
  Message("[PM-CV4] area_calls=%d fallback=%d no_update=%d fits_total=%.0f hits_total=%.0f checks_total=%.0f wide_fail=%.0f seed_fail=%.0f\n",cv_calls,cv_fallback,cv_unchanged,cv_fitted,cv_hits,cv_checks,cv_wide_fail,cv_seed_fail);
  Message("[PM-INTERFACE-HEAT] closure=%d film=%d pressure_sat=%d patches=%d rejected_cuts=%d geometry_m2=%.12g usable_m2=%.12g excluded_film_m2=%.12g discarded_disconnected_m2=%.12g Q_requested_W=%.12g Q_via_mass_W=%.12g gross_limited_kg_s=%.12g max_closure_residual_W_m2=%.12g\n",
    PM_MACRO_CLOSURE,PM_FILM_ENABLED,PM_MACRO_TSAT_PRESSURE,pm_ih_patch_count,pm_ih_cut_rejected,
    geometry*PM_INTEGRAL_FACTOR,active_area*PM_INTEGRAL_FACTOR,pm_ih_shadow_area*PM_INTEGRAL_FACTOR,
    pm_ih_discarded_area*PM_INTEGRAL_FACTOR,pm_ih_heat_W*PM_INTEGRAL_FACTOR,mac*PM_HFG*PM_INTEGRAL_FACTOR,
    pm_ih_limited_kg_s*PM_INTEGRAL_FACTOR,closure_error);
 }

 pm_closure_report("cache");
 Message("[PM] latest wall birth rejection counts 1..7: %d %d %d %d %d %d %d\n",
  reject[1],reject[2],reject[3],reject[4],reject[5],reject[6],reject[7]);
 Message("[PM-P FINAL HEAT] last accepted-state coupling: net=%.9g " PM_HEAT_UNIT " throughput=%.9g " PM_HEAT_UNIT " max|Tfinal-Tref|=%.9g K; UDM46=reference,47=K,48=Tref,49=end-state source,50=dT.\n",
  pm_heat_net_W,pm_heat_throughput_W,pm_heat_max_dT);
}
static void pm_physics_commit(void)
{
 int i,born=0,rewet=0,dried=0;PMCounter step;
 double dt,when;
 if(!Data_Valid_P()){pm_die("Cannot accept an invalid transient solution.");return;}
 when=(double)CURRENT_TIME;step=N_TIME;
 dt=pm_cache_dt;
 if(!pm_next_interval(when,N_TIME,dt)||!ml_plan_matches((long long)N_TIME,when,dt)){
  pm_die("Film history and vapor source must cover the same interval.");return;
 }
 pm_complete_diagnostics();
 pm_geometry_fields(1);
 for(i=0;i<cv_nfluid;i++){
  PMCell *p=&pm_cells[cv_output[i]];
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
  w->hist[PF_TIME]=when;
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
  w->hist[PF_STATS_TIME]=when;
  w->hist[PF_ACCEPTED_STEP]=(double)step;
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

DEFINE_ADJUST(tana_dp3_update,domain)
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
 cv_invalidate();
 pm_update(domain);
 cv_assembly=pm_ready&&pm_cache_valid&&!pm_bridge_pending&&!pm_fault&&pm_adjust_step==N_TIME;
 pmw_add(&pmw_adjust_s,tm);pmw_adjust_n++;
#endif
}
DEFINE_LINEARIZED_MASS_TRANSFER(tana_dp3_transfer,c,t,fi,fsi,ti,tsi,lf,lt)
{
 (void)fsi;(void)tsi;
#if !RP_HOST
 if(pm_amr_paused_sources()){if(lf)*lf=0.0;if(lt)*lt=0.0;return 0.0;}
 return pm_transfer(c,t,fi,ti,lf,lt);
#else
 if(lf)*lf=0.0;if(lt)*lt=0.0;return 0.0;
#endif
}
DEFINE_SOURCE(tana_dp3_film_vapor,c,t,dS,eqn)
{
 dS[eqn]=0.0;
#if !RP_HOST
 if(pm_amr_paused_sources())return 0.0;
 return ml_vapor_source(c,t);
#else
 return 0.0;
#endif
}
DEFINE_SOURCE(tana_dp3_heat,c,t,dS,eqn)
{
 dS[eqn]=0.0;
#if !RP_HOST
 if(pm_amr_paused_sources())return 0.0;
 return pm_energy(c,t,&dS[eqn]);
#else
 return 0.0;
#endif
}
DEFINE_PROFILE(tana_dp3_zero_heat_fluid,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,0);
#endif
}
DEFINE_PROFILE(tana_dp3_zero_heat_solid,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,1);
#endif
}
DEFINE_ON_DEMAND(tana_dp3_step_trace_on)
{
#if !RP_HOST
 pm_accepted_trace_enabled=1;
#endif
}

DEFINE_ON_DEMAND(tana_dp3_step_trace_off)
{
#if !RP_HOST
 pm_accepted_trace_enabled=0;
#endif
}

/* Physical dt only. All three constraints use accepted state, no source multiplier.
 * Staging limits are for validation; not calibrated production dt. */
DEFINE_DELTAT(dp_adaptive_dt,d)
{
 real next=CURRENT_TIMESTEP;
 (void)d;
#if !RP_HOST
 int i;
 if(!pm_ready || pm_amr_interpolating || !pm_finite(next) || !(next>0.))next=0.;
 else{
  double limit=pm_min(R1_DT_MAX,1.12*next);
  /* Do not grow before a real accepted step or immediately after a restart. */
  if(pm_bridge_pending)limit=pm_min(limit,next);
  for(i=0;i<pm_nlc;i++){
   PMLocalCell *l=&pm_lc[i];PMCell *p=&pm_cells[l->gi];
   double u,v,w=0.,speed,src;
   if(!p->fluid)continue;
   u=C_U(l->c,l->t);v=C_V(l->c,l->t);
#if RP_3D
   w=C_W(l->c,l->t);
#endif
   speed=sqrt(u*u+v*v+w*w);
   src=(p->ih_pos+p->ih_neg+p->mlraw)/pm_min(p->rl,p->rv);
   if(!pm_finite(speed)||!pm_finite(src)||src<0.||!(p->p>0.)){limit=0.;break;}
   if(speed>0.)limit=pm_min(limit,.25*p->h/speed);
   if(src>0.)limit=pm_min(limit,.45/src);
   if(p->av>1.e-5&&p->av<1.-1.e-5)
    limit=pm_min(limit,.5*sqrt((p->rl+p->rv)*p->h*p->h*p->h/(4.*PM_PI*PM_SIGMA)));
  }
  next=(real)limit;
 }
#if RP_NODE
 next=PRF_GRLOW1(next);
#endif
#endif
 node_to_host_real_1(next);
 if(!(next>=R1_DT_MIN))Error("R1 unsafe dt, invalid fields or unbound mesh. Stop and reload last accepted state.\n");
#if !RP_NODE
 Message("[R1-DT] step=%lld t=%.14g next_s=%.14g\n",(long long)N_TIME,(double)CURRENT_TIME,(double)next);
#endif
 return next;
}
/* Start a bounded adaptation transaction. No advance is allowed between
 * this hook and the rebind. Controller verifies face histories separately. */
DEFINE_ON_DEMAND(dp_before_adapt)
{
#if !RP_HOST
 if(!pm_ready||pm_amr_interpolating||!pm_accepted_view(CURRENT_TIME,N_TIME,CURRENT_TIMESTEP))
   pm_die("AMR requires a prepared accepted boundary");
 if(!pm_gate("pre-adapt boundary"))return;
 pm_amr_time=CURRENT_TIME;pm_amr_step=N_TIME;pm_amr_source_queries=0;
 pm_amr_interpolating=1;pm_cache_valid=0;
#endif
}

#if !RP_HOST
static int cv_capture_armed;
static int snap_capture(void);
#endif
DEFINE_ON_DEMAND(dp_arm_capture)
{
#if !RP_HOST
 cv_capture_armed=1;
#endif
}
DEFINE_EXECUTE_AT_END(tana_dp3_commit)
{
#if !RP_HOST
 double tm=pmw_now(),cleanup_start,nested_before;
#endif
 pm_pressure_sync();
#if !RP_HOST
 cv_invalidate();
 if(!pm_commit())return;
 nested_before=pm_perf.fields+pm_perf.physics+pm_perf.pair+pm_perf.publish+pm_perf.commit;
 cleanup_start=pmw_now();
 dp_watch();
 if(cv_capture_armed){
  int err=snap_capture();
  if(err)Message("[CV4 AUTO] rank=%d error=%d\n",pm_rank(),err);
  if(!pm_all_ok(!err)){Error("CV4: incomplete automatic capture.\n");return;}
 }
 pmw_add(&pmw_cleanup_s,cleanup_start);
 pmw_cleanup_nested_s+=pm_perf.fields+pm_perf.physics+pm_perf.pair+pm_perf.publish+pm_perf.commit-nested_before;
 pmw_add(&pmw_commit_s,tm);pmw_commit_n++;
 if(N_TIME>0&&N_TIME%500==0&&pmw_last_report_step!=(long long)N_TIME){
  pmw_last_report_step=(long long)N_TIME;pmw_report();
 }
#endif
}
DEFINE_ON_DEMAND(tana_dp3_start)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_amr_interpolating=0;
 pm_start(Get_Domain(1),0);
#endif
}
DEFINE_ON_DEMAND(tana_dp3_resume)
{
 fprintf(stderr,"[PM-HN] resume entered\n");fflush(stderr);
 pm_pressure_sync();
#if !RP_HOST
 fprintf(stderr,"[PM-HN rank %d] past pressure sync\n",pm_rank());fflush(stderr);
 pm_amr_interpolating=0;
 pm_start(Get_Domain(1),1);
#endif
}
DEFINE_ON_DEMAND(tana_dp3_report)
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
DEFINE_ON_DEMAND(tana_dp3_retime)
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
DEFINE_ON_DEMAND(tana_dp3_fast_profile)
{
#if !RP_HOST
 if(!pm_gate("FAST profile status"))return;
 pm_fast_profile_print();cv3_profile();
 if(pm_rank()==0)Message("[CV4 A2] compact=%lld full=%lld\n",cv_compact,cv_full);
#endif
}
DEFINE_ON_DEMAND(tana_dp3_fast_profile_reset)
{
#if !RP_HOST
 if(!pm_gate("FAST profile reset status"))return;
 pm_fast_profile_clear();cv_compact=cv_full=0;cv3_s=cv3_kernel_s=cv3_local=cv3_all=cv3_batches=0.;
#endif
}
#if !RP_HOST
static void pm_select_closure(enum PMMacroVariant variant)
{
 Domain *d=Get_Domain(1);
 /* Fresh CFF loads can probe the source before resume. */
 if(!pm_ready){pm_fault=0;pm_fault_text[0]='\0';}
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
DEFINE_ON_DEMAND(tana_dp3_closure_local_tanasawa)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_select_closure(PM_CLOSURE_LOCAL_TANA);
#endif
}
DEFINE_ON_DEMAND(tana_dp3_closure_report)
{
#if !RP_HOST
 if(pm_ready&&pm_gate("closure status"))pm_closure_report("cache");
#endif
}

DEFINE_ON_DEMAND(tana_dp3_fast_verify)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_fast_verify(Get_Domain(1));
#endif
}

/* Automatic file-read callbacks invalidate RAM ONLY; synchronized OnDemand
 * start/resume rebuilds the mesh and verifies persistent face history. */
DEFINE_EXECUTE_AFTER_CASE(tana_dp3_after_case,libname)
{
 (void)libname;
#if !RP_HOST
 pm_accepted_trace_enabled=0;
 pm_macro_variant=PM_CLOSURE_LOCAL_TANA;
 pm_invalidate_runtime();
 
#endif
}
DEFINE_EXECUTE_AFTER_DATA(tana_dp3_after_data,libname)
{
 (void)libname;
#if !RP_HOST
 pm_accepted_trace_enabled=0;
 pm_macro_variant=PM_CLOSURE_LOCAL_TANA;
 pm_invalidate_runtime();
 
#endif
#if RP_HOST || !RP_NODE
 Message("[PM FINAL] %s data read: RAM invalidated. Set dt, then execute matching *_resume. Failed-step fields are NOT accepted history.\n",PM_RELEASE_BUILD);
#endif
}
DEFINE_EXECUTE_ON_LOADING(tana_dp3_version,libname)
{
#if RP_HOST || !RP_NODE
 Message("[PM FINAL] %s library=%s geometry=%d model=%d signature=%.0f; file=%s built=%s %s\n",
  PM_RELEASE_BUILD,libname,PM_GEOMETRY,PM_MODEL_KIND,(double)PM_HISTORY_SIGNATURE,__FILE__,__DATE__,__TIME__);
#else
 (void)libname;
#endif
}


/* Local-only, 3ddp Win64 snapshot for approved CV4 AMR segment.
 * No state edits. Owner ranks write disjoint records to a per-session section.
 * The host reads only after the demand callback returns on all ranks. */
#if !RP_HOST
extern __declspec(dllimport) void * __stdcall OpenFileMappingA(unsigned long,int,const char *);
extern __declspec(dllimport) void * __stdcall MapViewOfFile(void *,unsigned long,unsigned long,unsigned long,size_t);
extern __declspec(dllimport) int __stdcall UnmapViewOfFile(const void *);
extern __declspec(dllimport) int __stdcall CloseHandle(void *);
#define SNAP_NC (pm_nt)
#define SNAP_NW 30484
#define SNAP_NHEAD 1024
static int snap_capture(void) {
 int i,k,rank=pm_rank(),nc=0,nf=0;
 FILE *fp; char name[100]; void *h; double *buf,*v;
 size_t len=(SNAP_NHEAD+8*SNAP_NC+33*SNAP_NW)*sizeof(double);
 if(!pm_ready || pm_nt<1 || pm_nt>PM_MAX_CELLS || pm_nf!=SNAP_NW || rank<0 || rank>=128 ||
    pm_committed_step!=N_TIME || pm_fault || sizeof(real)!=8) return 1;
 fp=fopen("capture.id","rb");
 if(!fp)return 2;
 i=fscanf(fp,"%99s %d",name,&k);fclose(fp);
 if(i!=2||k!=pm_nt||strncmp(name,"CV4_",4))return 3;
 h=OpenFileMappingA(2,0,name);if(!h)return 4;
 buf=(double *)MapViewOfFile(h,2,0,0,len);
 if(!buf){CloseHandle(h);return 5;}
 for(i=0;i<pm_nlc;i++){
  PMLocalCell *l=&pm_lc[i];PMCell *p=&pm_cells[l->gi];Thread *t=l->t;cell_t c=l->c;
  v=buf+SNAP_NHEAD+8*l->gi;
  v[0]=p->x;v[1]=p->y;v[2]=p->z;v[3]=p->zone;
  v[4]=C_T(c,t);
  if(p->fluid){
   Thread *tv=THREAD_SUB_THREAD(t,PM_VAPOR_INDEX);
   double u=C_U(c,t),vv=C_V(c,t),w=C_W(c,t);
   v[5]=C_VOF(c,tv);v[6]=C_P(c,t)+pm_operating_pressure;v[7]=sqrt(u*u+vv*vv+w*w);
  }else{v[5]=0.;v[6]=0.;v[7]=0.;}
  nc++;
 }
 for(i=0;i<pm_nlf;i++){
  PMLocalFace *l=&pm_lf[i];
  if(l->solid)continue;
  v=buf+SNAP_NHEAD+8*SNAP_NC+33*l->gi;
  v[0]=l->x;v[1]=l->y;v[2]=l->z;v[3]=THREAD_ID(l->t);
  for(k=0;k<29;k++)v[4+k]=F_UDMI(l->f,l->t,20+k);
  nf++;
 }
 v=buf+8*rank;v[0]=(double)N_TIME;v[1]=CURRENT_TIME;v[2]=nc;v[3]=nf;v[4]=pm_ranks();v[5]=rank;
 UnmapViewOfFile(buf);CloseHandle(h);return 0;
}
#endif
DEFINE_ON_DEMAND(dp_capture)
{
#if !RP_HOST
 int err=snap_capture();
 if(err)Message("[CV4 SNAP] rank=%d capture error %d\n",pm_rank(),err);
#if RP_NODE
 err=PRF_GISUM1(err);
#endif
 if(err)Error("CV4: incomplete online fields, stopping before publication.\n");
#endif
}


/* AMR1. One byte per global PM cell, in capture order. UDM63 is
   scratch after completed seeding. Never call inside an iteration. */
DEFINE_ON_DEMAND(dp_amr_mark)
{
#if !RP_HOST
 int i,ok=1,n=0,ref=0,coarse=0;
 long long step=-1;
 FILE *file;
 unsigned char *m;
 if(!pm_all_ok(pm_ready && !pm_fault && !pm_amr_interpolating &&
               pm_committed_step==N_TIME && pm_nt>0)){
  Error("AMR1 mark requires a committed state.\n");return;
 }
 m=(unsigned char*)malloc((size_t)pm_nt);
 file=fopen("amr.bin","rb");
 if(!file||!m)ok=0;
 if(ok && (fread(&step,sizeof(step),1,file)!=1 || fread(&n,sizeof(n),1,file)!=1 ||
      step!=(long long)N_TIME || n!=pm_nt ||
      fread(m,1,(size_t)n,file)!=(size_t)n || fgetc(file)!=EOF))ok=0;
 if(file)fclose(file);
 if(ok)for(i=0;i<pm_nlc;i++){
  PMLocalCell *l=&pm_lc[i];PMCell *p=&pm_cells[l->gi];
  int val=m[l->gi];
  if(!val)continue;
  if(val>2||!p->fluid||p->zone!=206||C_VOF(l->c,THREAD_SUB_THREAD(l->t,PM_VAPOR_INDEX))!=0.0){ok=0;break;}
  if(val==1)ref++;else coarse++;
 }
 if(!pm_all_ok(ok)){free(m);Error("AMR1 invalid marker or nonliquid target.\n");return;}
 for(i=0;i<pm_nlc;i++){
  PMLocalCell *l=&pm_lc[i];C_UDMI(l->c,l->t,63)=(real)m[l->gi];
 }
 free(m);
#if RP_NODE
 ref=PRF_GISUM1(ref);coarse=PRF_GISUM1(coarse);
#endif
 if(pm_rank()==0)Message("[AMR1 MARK] step=%lld cells=%d refine=%d coarsen=%d\n",step,n,ref,coarse);
#endif
}
