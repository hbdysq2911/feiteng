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
/* Canonical FINAL engine, frozen 2026-10-21; new-history mainline.
 * Startup uses a bounded, consistent first-interval predictor, no history
 * rewinding. Old signature3001 must use the separate compatibility copy.
 * Canonical FINAL engine. Do not compile directly; use generated standaloneC.
 * Geometry1 axisymmetric,2 planar unit depth,3 true xyz.
 * Never validated in Fluent/MPI here. See README and validation report. */
#ifndef PM_FLUENT_H
#define PM_FLUENT_H
#include "udf.h"
#include "sg.h"
#include "sg_mphase.h"
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>
#include <time.h>
#include <stdio.h>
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
static double pm_reference_rhov(double Ts)
{
#if PM_TSAT_MODE == 1
 static double value=-1.0;
 if(value<0.0)value=pm_rhov_sat(PM_TSAT_CONST);
 return value;
#else
 return pm_rhov_sat(Ts);
#endif
}
static double pm_deadband(double d,double eps)
{ return d>eps?d-eps:(d< -eps?d+eps:0.0); }
static double pm_band_weight(double av,double lo,double hi)
{
 double z; if(av<=lo||av>=hi) return 0.0;
 z=(av-lo)/(hi-lo);return 16.0*z*z*(1.0-z)*(1.0-z);
}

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
enum PMCellUDM {PC_INDEX=20,PC_GAX,PC_GAY,PC_GTX,PC_GTY,PC_GA,
 PC_MAC_RAW,PC_MAC,PC_ML_RAW,PC_ML,PC_TOTAL,PC_LIMIT,PC_CO,PC_AOV,
 PC_DELTA,PC_QML,PC_STATUS,PC_CONNECTED,PC_TW,PC_TRIAL,PC_TIME,
 PC_PABS,PC_TSAT,PC_KAPPA,PC_BIRTHS,PC_RHOV_SAT};
enum PMFaceUDM {PF_DELTA=20,PF_ALPHA,PF_STATE,PF_BIRTH,PF_TIME,
 PF_WET_COUNT,PF_GENERATION,PF_DELTA0,PF_UNUSED28,PF_UNUSED29,PF_STATS_TIME,
 PF_SIGNATURE,PF_EVAP,PF_LOSS,PF_RETURN,PF_Q,PF_TW,PF_SPEED,PF_RM,
 PF_CA,PF_REJECT,PF_DEPOSITED,PF_RHOL};
/* Face storage is distinct from cell UDM. 43/44 are restart fingerprints;
 * 28/29 reserved zero, no single-bubble radius assumptions. */
enum PMState {PS_UNSEEN=0,PS_WET=1,PS_FILM=2,PS_DRY=3};
typedef struct {
 int owner,fluid,zone,heat_required,heat_seen,transfer_seen;double x,y,z,V,h,av,T,rl,rv,kl,kv,mu,p,Ts;
 int off,nn,first,connected,gradient_ok,normal_ok;double gx,gy,gz,tx,ty,tz,ga,nx,ny,nz,kappa,normal_grad[3][3];
 double macro,ml,mlraw,factor,co,energy,birth_volume,old_volume,area;
 double energy_diag,energy_Tref;
 double udm[PM_UDM_COUNT];
} PMCell;
typedef struct {
 int wall,shadow,ci,si,next,smooth;double x,y,z,A,nx,ny,nz,df,ds,h;
 double base,trial,qraw,q,qbase,qfilm,qregular,Tw,speed,Rm,Ca,predicted,
 active_dt,birth_time,film_duration,conductance,regular_fraction;
 int born,fresh,reject,thermal;
 double hist[PM_UDM_COUNT];
} PMFace;
typedef struct {cell_t c;Thread *t;int gi;} PMLocalCell;
typedef struct {
 face_t f;Thread *t;int gi,solid;cell_t c0;Thread *t0;
 double x,y,z,A,ax,ay,az;
} PMLocalFace;
enum {PM_CW=16,PM_EW=8,PM_FHDR=13,PM_FW=PM_FHDR+PM_UDM_COUNT-20};
static PMCell *pm_cells=NULL;
static PMFace *pm_faces=NULL;
static PMLocalCell *pm_lc=NULL;
static PMLocalFace *pm_lf=NULL;
static int *pm_neighbors=NULL,*pm_queue=NULL;
static real *pm_saved_edges=NULL;
static double (*pm_gradient_weights)[3]=NULL;
static void pm_prepare_geometry(void);
/* Rank-order permutation + variable-width persistent field buffers.
 * Fluid: T,av,rhol,rhov,kl,kv,mul,pabs,Tsat (9); solid: T,k (2). */
static int *pm_fast_order=NULL,*pm_fast_counts=NULL,*pm_fast_sizes=NULL,*pm_fast_offsets=NULL;
static real *pm_fast_local=NULL,*pm_fast_global=NULL;
static int pm_fast_nr=0,pm_fast_total=0,pm_fast_audit_step=-1;
static void pm_fast_release(void);
static int pm_nc=0,pm_nt=0,pm_nf=0,pm_nlc=0,pm_nlf=0,pm_ne=0;
static int pm_ready=0,pm_cache_valid=0,pm_cache_step=-1,pm_cache_iter=-1;
static int pm_fault=0;static char pm_fault_text[256]="";
static int pm_boundary_notice=0,pm_preflight_notice=0;
static int pm_bridge_pending=0,pm_bridge_used=0,pm_bridge_locked=0;
static int pm_bridge_base_step=-1,pm_adjust_step=-1,pm_seen_step=-1;
static int pm_committed_step=-1;
static double pm_bridge_base_time=-1.0,pm_seen_time=-1.0;
static void pm_prepare_resume_bridge(Domain *d);
static void pm_refresh_bridge_heat(void);
static void pm_deposit_bridge_births(void);
static void pm_check_phase_ledger(void);
static double pm_last_commit=-1.0,pm_cache_time=-1.0,pm_cache_dt=0.0;
static double pm_heat_net_W=0.0,pm_heat_throughput_W=0.0,pm_heat_max_dT=0.0;
static void pm_physics_update(Domain *d,double when,int step,double dt);
static void pm_physics_start(Domain *d,int resume);
static void pm_physics_commit(void);
static void pm_report(void);

/* Extra REPORTING ONLY. Per-start/resume accepted-step segment, NOT saved
 * into data and NOT claimed to be the whole bubble-cycle history. All node
 * replicas hold the same global rates; NEVER PRF-sum these replicas again. */
static double pm_seg_start=0.0,pm_seg_evap=0.0,pm_seg_cond=0.0,pm_seg_film=0.0;
static int pm_seg_steps=0,pm_seg_last_step=-1,pm_seg_valid=0;
static void pm_gross_segment_reset(void);
static void pm_gross_segment_accept(void);
static void pm_gross_report(void);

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
  PM_INTERFACE_GRAD_MIN,PM_TEMP_DEADBAND,PM_MAX_MASS_CO,PM_MAX_DONOR_FRACTION,
  PM_WET_ALPHA_V_MAX,PM_SWEEP_ALPHA_V,PM_REWET_STEPS,PM_MIN_SWEEP_ALPHA_CHANGE,
  PM_MIN_TANGENT_GRAD,PM_CA_MIN,PM_CA_MAX,PM_DRY_DELTA,PM_MAX_FILM_CELL_FRACTION,
  PM_WALL_NORMAL_COS_MIN,PM_MIN_CURVATURE_RADIUS_IN_H,PM_MAX_LOCAL_RM,
  PM_MIN_NORMAL_DISTANCE_RATIO,PM_HEAT_BALANCE_REL_TOL,PM_HEAT_BALANCE_ABS_TOL,PM_GEOM_TOL};
 for(i=0;i<(int)(sizeof(finite_values)/sizeof(finite_values[0]));i++)
  if(!pm_finite(finite_values[i])){pm_die("Nonfinite physical/configuration parameter.");return;}
 if(PM_TEMP_DEADBAND<0.0||PM_WET_ALPHA_V_MAX<0.0||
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
    !pm_finite(PM_MAX_FILM_CELL_FRACTION)||PM_MAX_FILM_CELL_FRACTION<=0.0||PM_MAX_FILM_CELL_FRACTION>1.0||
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
  PM_ALPHA_MIN,PM_ALPHA_MAX,PM_INTERFACE_GRAD_MIN,PM_TEMP_DEADBAND,PM_MAX_MASS_CO,PM_MAX_DONOR_FRACTION,
  PM_WET_ALPHA_V_MAX,PM_SWEEP_ALPHA_V,PM_REWET_STEPS,PM_MIN_SWEEP_ALPHA_CHANGE,
  PM_MIN_TANGENT_GRAD,PM_CA_MIN,PM_CA_MAX,PM_DRY_DELTA,PM_MAX_FILM_CELL_FRACTION,
  PM_WALL_NORMAL_COS_MIN,PM_MIN_CURVATURE_RADIUS_IN_H,PM_MAX_LOCAL_RM,
  PM_MIN_NORMAL_DISTANCE_RATIO,PM_FILM_ENABLED,PM_WALL_COUNT,PM_PIT_COUNT,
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
 double tol=pm_min(64.0*DBL_EPSILON*pm_max(1.0,pm_max(fabs(a),fabs(b))),1.0e-7*dt);
 return pm_finite(a)&&pm_finite(b)&&pm_finite(dt)&&dt>0.0&&fabs(a-b)<=tol;
}
static int pm_bridge_view(double when,int step,double dt)
{
 double tol;
 if(!pm_finite(dt)||dt<=0.0||!pm_finite(pm_cache_dt)||pm_cache_dt<=0.0||
    fabs(dt-pm_cache_dt)>1.0e-12*pm_cache_dt||!pm_finite(when))return 0;
 if(step!=pm_bridge_base_step&&step!=pm_cache_step)return 0;
 tol=pm_min(64.0*DBL_EPSILON*pm_max(1.0,pm_max(fabs(when),fabs(pm_cache_time))),1.0e-7*dt);
 if(when<pm_bridge_base_time-tol||when>pm_cache_time+tol)return 0;
 return step==pm_cache_step&&pm_clock_equal(when,pm_cache_time,dt)?2:1;
}
static void pm_invalidate_runtime(void)
{
 pm_ready=pm_cache_valid=0;pm_cache_step=pm_cache_iter=-1;
 pm_seg_valid=0;
 pm_cache_time=-1.0;pm_cache_dt=0.0;pm_last_commit=-1.0;
 pm_bridge_pending=pm_bridge_used=pm_bridge_locked=0;
 pm_bridge_base_step=pm_adjust_step=pm_seen_step=pm_committed_step=-1;
 pm_bridge_base_time=pm_seen_time=-1.0;
}
static void pm_free_mesh(void)
{
 pm_fast_release();
 free(pm_cells);free(pm_faces);free(pm_neighbors);free(pm_queue);
 free(pm_lc);free(pm_lf);free(pm_saved_edges);free(pm_gradient_weights);pm_gradient_weights=NULL;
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
 const int order[8]={0,1,2,6,3,4,5,7};
 for(i=0;i<8;i++){int k=order[i];if(u[k]<v[k])return -1;if(u[k]>v[k])return 1;}return 0;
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
static int pm_index(cell_t c,Thread *t)
{
 real x[ND_ND];double key;int i;C_CENTROID(x,c,t);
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
 return pm_find(FLUID_THREAD_P(t),THREAD_ID(t),x[0],x[1],PM_Z(x));
}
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
 double x0,y0,x1,y1,tri,area,vol,am,dx,dy,dz,dist,edge_length;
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
   v[15]=PM_Z(x);v[6]=C_T(c,t);v[10]=FLUID_THREAD_P(t)?0.0:C_K_L(c,t);v[14]=pm_rank();
   area=vol=0.0;
   c_face_loop(c,t,n){
    f=C_FACE(c,t,n);ft=C_FACE_THREAD(c,t,n);
#if PM_GEOMETRY == 3
    /* Convex conformal polyhedron: sum face pyramids. Fluent's 3D metric
     * is authoritative; no planar edge or radial volume assumptions. */
    F_AREA(a,f,ft);F_CENTROID(xn,f,ft);
    am=sqrt(a[0]*a[0]+a[1]*a[1]+PM_Z(a)*PM_Z(a));
    if(!pm_finite(am)||am<=0.0){pm_die("Invalid 3D face area.");continue;}
    vol+=fabs((xn[0]-x[0])*a[0]+(xn[1]-x[1])*a[1]+(PM_Z(xn)-PM_Z(x))*PM_Z(a))/3.0;
#else
    if(F_NNODES(f,ft)!=2){pm_die("2D geometry requires 2-node edges.");continue;}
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
    }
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
  if(build){p->fluid=v[0]==0.0;p->zone=(int)v[1];p->x=v[2];p->y=v[3];p->z=v[15];p->V=v[4];p->h=v[5];p->first=-1;}
  else if(p->zone!=(int)v[1]||p->x!=v[2]||p->y!=v[3]||p->z!=v[15]||p->V!=v[4]||p->h!=v[5])pm_die("Fixed cell geometry/key changed.");
  if(build)p->owner=(int)v[14];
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
    v=ae+k*PM_EW;idx=pm_find(1,(int)v[3],v[4],v[5],v[7]);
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
   dx=p->x-w->x;dy=p->y-w->y;dz=p->z-w->z;dist=sqrt(dx*dx+dy*dy+dz*dz);w->df=fabs(dx*w->nx+dy*w->ny+dz*w->nz);
   if(dist<=0.0||w->df<PM_MIN_NORMAL_DISTANCE_RATIO*dist)pm_die("Skew fluid wall cell: normal heat path invalid.");
   dx=sp->x-w->x;dy=sp->y-w->y;dz=sp->z-w->z;dist=sqrt(dx*dx+dy*dy+dz*dz);w->ds=fabs(dx*w->nx+dy*w->ny+dz*w->nz);
   if(dist<=0.0||w->ds<PM_MIN_NORMAL_DISTANCE_RATIO*dist)pm_die("Skew solid wall cell: normal heat path invalid.");
   w->h=p->V/w->A;w->next=p->first;p->first=k;p->area+=w->A;
   for(s=20;s<PM_UDM_COUNT;s++)w->hist[s]=v[PM_FHDR+s-20];
  }else{
   PMFace *w=&pm_faces[k];
   if(w->wall!=(int)v[0]||w->ci!=ci||w->si!=si||w->x!=v[1]||w->y!=v[2]||w->z!=v[10]||w->A!=v[7]||w->nx!=v[8]||w->ny!=v[9]||w->nz!=v[12])pm_die("Fixed wall geometry changed.");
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
{memset(&pm_perf,0,sizeof(pm_perf));}
static void pm_fast_profile_print(void)
{
 if(pm_rank()!=0)return;
 Message("[PM-FAST FINAL] rank0 C-clock seconds (NOT a portable wall timer): fields=%.6g physics=%.6g pair=%.6g publish=%.6g end_checks_commit=%.6g.\n",
  pm_perf.fields,pm_perf.physics,pm_perf.pair,pm_perf.publish,pm_perf.commit);
 Message("[PM-FAST FINAL] collect calls fast=%.0f full/audit=%.0f; compact global replica=%.6g MB/call; tsat owner eval=%.0f exact-pressure cache-hit=%.0f psat-in-tsat=%.0f (rank0 counters). Normal steps: physics EACH Adjust; consumed first predictor: regular heat refresh only.\n",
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

static void pm_publish(int publish_history)
{
 int i,s;for(i=0;i<pm_nlc;i++){
  PMLocalCell *l=&pm_lc[i];PMCell *p=&pm_cells[l->gi];
  for(s=20;s<PM_UDM_COUNT;s++)C_UDMI(l->c,l->t,s)=p->udm[s];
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
 int i,used=0,view;double stamp;
 if(!pm_gate("previous callback status"))return;
 if(!pm_ready)pm_die("Execute matching pmf_tanasawa_3d_start/resume before iteration.");
 if(!pm_gate("Adjust readiness"))return;
 /* Only synchronized hooks may decide a global source-freeze policy.
  * Zero-wall and zero-fluid ranks still take every collective. */
 if(pm_bridge_pending){
  view=pm_bridge_view((double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP);
  if(!pm_all_ok(view>0))pm_die("Preflight/first Adjust outside prepared interval; set dt before pmf_tanasawa_3d_resume. Reload data after a failed step.");
  if(!pm_gate("resume interval identity"))return;
  /* Fluent also invokes Adjust BEFORE time stepping begins (official 3.5).
   * This is not a solved physical interval: leave the predictor pending,
   * do not commit, and do not consume/reset early-source coverage. */
  if(pm_all_ok(view==1)){
   if(!pm_preflight_notice&&pm_rank()==0)
    Message("[PM FINAL] PREFLIGHT_ADJUST time=%.17g step=%d; predictor stays pending for %.17g/%d. No history advanced.\n",
     (double)CURRENT_TIME,N_TIME,pm_cache_time,pm_cache_step);
   pm_preflight_notice=1;return;
  }
  if(!pm_all_ok(view==2))pm_die("Ranks disagree on preflight versus physical first-Adjust clock view.");
  if(!pm_gate("first Adjust rank-clock agreement"))return;
  used=!pm_all_ok(!pm_bridge_used);
  pm_bridge_locked=used;pm_bridge_pending=0;
  if(pm_rank()==0)Message("[PM FINAL] first Adjust: predictor consumed=%d; %s. step=%d time=%.17g dt=%.17g\n",
   used,used?"freeze phase/film ONLY for this resumed interval":"normal per-Adjust physics",N_TIME,(double)CURRENT_TIME,pm_cache_dt);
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
 stamp=pm_fast_clock();pm_publish(0);pm_perf.publish+=pm_fast_clock()-stamp;
}
static void pm_start(Domain *d,int resume)
{
 if(pm_rank()==0)Message("[PM FINAL] PREPARE_ENTRY build=%s file=%s compiled=%s %s geometry=%d model=%d mode=%s current_time=%.17g step=%d dt=%.17g iter=%d\n",
  PM_RELEASE_BUILD,__FILE__,__DATE__,__TIME__,PM_GEOMETRY,PM_MODEL_KIND,resume?"RESUME":"START",(double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP,N_ITER);
 pm_fault=0;pm_fault_text[0]='\0';
 if(!PM_CONFIG_CONFIRMED)pm_die("3D CONFIG NOT CONFIRMED: edit wall/shadow/pit IDs then set PM_CONFIG_CONFIRMED=1.");
 if(!pm_gate("configuration confirmation"))return;
 pm_free_mesh();
 if(!pm_collect(d,1)||!pm_gate("start/resume exchange"))return;
 pm_validate_config();
 if(!pm_gate("planar configuration / seed region"))return;
 pm_prepare_geometry();if(!pm_gate("fixed geometry stencils"))return;
 pm_ready=1;pm_physics_start(d,resume);
 if(!pm_gate("start/resume physics"))return;
 pm_prepare_resume_bridge(d);
 if(!pm_gate("next-interval predictor"))return;
 pm_pair_energy();if(!pm_gate("start/resume heat"))return;pm_publish(1);
 pm_heat_net_W=pm_heat_throughput_W=pm_heat_max_dT=0.0;
 pm_gross_segment_reset();
 if(pm_rank()==0)Message("[PM FINAL] %s; %s accepted t=%.17g step=%d; next interval ends t=%.17g step=%d dt=%.17g. No history advanced.\n",
  PM_RELEASE_BUILD,resume?"RESUMED":"STARTED",(double)CURRENT_TIME,N_TIME,pm_cache_time,pm_cache_step,pm_cache_dt);
 if(pm_rank()==0)Message("[PM FINAL] geometry=%d (1=axi,2=planar,3=3D), model=%d, Tsat-mode=%d Tconst=%.9g K; pits=%d. Fixed mesh, 64 GLOBAL UDM. Film history FINAL only.\n",
  PM_GEOMETRY,PM_MODEL_KIND,PM_TSAT_MODE,(double)PM_TSAT_CONST,PM_PIT_COUNT);
}
static int pm_require_cache(const char *caller)
{
 const char *reason=NULL;double dt=(double)CURRENT_TIMESTEP;int boundary=0;
 char detail[256];
 /* Iteration counters are solver bookkeeping, not source-cache epochs.
  * Identity uses the physical interval; a fresh matching Adjust is also
  * mandatory before commit. No silent arbitrary cross-step reuse. */
 if(!pm_ready||!pm_cache_valid)reason="not-prepared: run pmf_tanasawa_3d_resume after reading data";
 else if(!pm_finite(dt)||dt<=0.0||!pm_finite(pm_cache_dt)||pm_cache_dt<=0.0||
         fabs(dt-pm_cache_dt)>1.0e-12*pm_cache_dt)reason="dt-changed: set dt before resume";
 else {
  boundary=pm_bridge_pending&&strcmp(caller,"end")!=0&&
   pm_bridge_view((double)CURRENT_TIME,N_TIME,dt)>0;
  if(!boundary&&pm_cache_step!=N_TIME)reason="physical-step";
  else if(!boundary&&!pm_clock_equal(pm_cache_time,(double)CURRENT_TIME,dt))reason="physical-time";
 }
 if(reason){
  snprintf(detail,sizeof(detail),"%s %s reader=%s; iter=%d/%d step=%d/%d t=%.17g/%.17g dt=%.9g/%.9g",
   PM_RELEASE_BUILD,reason,caller,pm_cache_iter,N_ITER,pm_cache_step,N_TIME,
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
  pm_die("Nonfinite temperature/source in FINAL heat callback.");return 0.0;
 }
 *derivative=(real)(-pm_cells[i].energy_diag);
 return (real)source;
}
static void pm_heat_profile(Thread *t,int pos,int solid_side)
{
 face_t f;int s;
 if(pm_selected(THREAD_ID(t),&s)<0||s!=solid_side){pm_die("Zero-heat profile belongs only on configured wall/shadow IDs.");return;}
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
  pm_die("No matching Adjust assembled this interval; check the pmf_tanasawa_3d_update hook.");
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
 pm_check_phase_ledger();
 if(!pm_gate("phase/film/heat identity"))return;
 /* A frozen first interval cannot retroactively add new-film evaporation.
  * Detect its accepted wet->swept transition now; deposit tags only. */
 if(pm_bridge_locked)pm_deposit_bridge_births();
 if(!pm_gate("first-interval accepted deposition"))return;
 pm_physics_commit();if(!pm_gate("end-step film commit"))return;
 pm_gross_segment_accept();
 pm_committed_step=N_TIME;pm_bridge_locked=0;
 if(N_TIME==pm_bridge_base_step+1&&pm_bridge_base_step>=0&&pm_rank()==0)
  Message("[PM FINAL] FIRST_INTERVAL_ACCEPTED step=%d time=%.17g history_time=%.17g; original per-Adjust physics from the NEXT interval.\n",
   N_TIME,(double)CURRENT_TIME,pm_faces[0].hist[PF_TIME]);
 pm_perf.commit+=pm_fast_clock()-stamp;
 stamp=pm_fast_clock();pm_publish(1);pm_perf.publish+=pm_fast_clock()-stamp;
 if(PM_REPORT_EVERY>0 && N_TIME%PM_REPORT_EVERY==0) pm_report();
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
 for(n=0;n<p->nn;n++){
  PMCell *v=&pm_cells[pm_neighbors[p->off+n]];
  if(v->ga<1.0||p->ga<1.0)continue;
  d[0]=v->x-p->x;d[1]=v->y-p->y;d[2]=v->z-p->z;
  d2=d[0]*d[0]+d[1]*d[1]+d[2]*d[2];if(d2<=1.0e-30)continue;
  w=1.0/d2;ds=pm_scalar(v,which)-pm_scalar(p,which);
  for(k=0;k<PM_DIM;k++){
   b[k]+=w*d[k]*ds;
   for(l=0;l<PM_DIM;l++)A[k][l]+=w*d[k]*d[l];
  }count++;
 }
 return count>=PM_DIM&&pm_solve_wls(A,b,g);
}
static void pm_geometry_fields(void)
{
 int i,n,j,k,head=0,tail=0;double g[3];
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];pm_gradient(i,0,g);p->gx=g[0];p->gy=g[1];p->gz=g[2];
#if PM_DIAGNOSTIC_T_GRAD || PM_MODEL_KIND == 2
  pm_gradient(i,1,g);p->tx=g[0];p->ty=g[1];p->tz=g[2];
#else
  p->tx=p->ty=p->tz=0.0;
#endif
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
  PMCell *p=&pm_cells[i];p->normal_ok=1;
  for(k=0;k<PM_DIM;k++){
   if(!pm_gradient(i,2+k,g))p->normal_ok=0;
   for(j=0;j<PM_DIM;j++)p->normal_grad[k][j]=g[j];
  }
  if(p->normal_ok)for(k=0;k<PM_DIM;k++)p->kappa+=p->normal_grad[k][k];
 }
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
 nproj=p->gx*w->nx+p->gy*w->ny+p->gz*w->nz;
 gt=sqrt(pm_max(0.0,p->ga*p->ga-nproj*nproj));
 if(gt<PM_MIN_TANGENT_GRAD) {w->reject=3;return;}
 U=(p->av-prev)/(dt*gt);Ca=p->mu*U/PM_SIGMA;
 w->speed=U;w->Ca=Ca;
 if(Ca<PM_CA_MIN||Ca>PM_CA_MAX) {w->reject=4;return;}
 if(!pm_smooth_wall(w)) {w->reject=6;return;}
 Rm=pm_matching_radius(p,w);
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
 /* owner fields already exchanged by the synchronized wrapper */pm_geometry_fields();
 if(pm_cache_step!=step || pm_cache_time!=when) {
  pm_cache_step=step;pm_cache_time=when;pm_cache_dt=dt;
  for(i=0;i<pm_nf;i++) {
   PMFace *w=&pm_faces[i];
   if(w->hist[PF_SIGNATURE]!=(PM_HISTORY_SIGNATURE)) {pm_die("Missing/wrong model history signature. Start a NEW comparable run, or resume same model.");return;}
   w->base=w->hist[PF_DELTA];w->born=w->fresh=0;w->reject=0;
   w->active_dt=dt;w->birth_time=w->hist[PF_BIRTH];
  }
 } else if(fabs(dt-pm_cache_dt)>1.0e-12*dt) {pm_die("Time step changed during a physical step.");return;}
 /* Trial state is rebuilt EACH Adjust from accepted history. A tentative
  * crossing from an earlier inner iteration is not frozen as a real birth. */
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];w->base=w->hist[PF_DELTA];
  w->born=w->fresh=0;w->active_dt=dt;w->birth_time=w->hist[PF_BIRTH];
  w->reject=0;w->speed=w->Rm=w->Ca=w->predicted=0.0;
 }
 for(i=0;i<pm_nc;i++) {
  PMCell *p=&pm_cells[i];PMInput a;double Te;
  p->old_volume=p->birth_volume=0.0;p->ml=p->mlraw=p->energy=0.0;p->factor=1.0;p->co=0.0;
  for(slot=PC_GAX;slot<=PC_RHOV_SAT;slot++) p->udm[slot]=0.0;
  for(k=p->first;k>=0;k=pm_faces[k].next) p->old_volume+=pm_faces[k].base*pm_faces[k].A;
  memset(&a,0,sizeof(a));a.av=p->av;a.rl=p->rl;a.rv=p->rv;a.T=p->T;a.Ts=p->Ts;a.pv=p->p;
  /* Tanasawa uses SATURATED reference density, not an arbitrary old case's
   * material vapor density. The limiter still uses actual VOF p->rv. */
  if(PM_MODEL_KIND==PM_TANASAWA) a.rv=pm_reference_rhov(p->Ts);
  a.kl=p->kl;a.kv=p->kv;a.gax=p->gx;a.gay=p->gy;a.gaz=p->gz;a.gTx=p->tx;a.gTy=p->ty;a.gTz=p->tz;
  a.hfg=PM_HFG;a.Rv=PM_RV;a.ac=PM_ACCOMMODATION;a.fe=PM_LEE_FE;a.fc=PM_LEE_FC;a.cl=PM_IHF_CL;a.cv=PM_IHF_CV;
  p->macro=0.0;
  if(pm_macro_interface_active(p->av,p->ga)) {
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
  for(k=p->first;k>=0;k=pm_faces[k].next)if(pm_faces[k].fresh&&pm_faces[k].base<=PM_DRY_DELTA){
   PMFace *w=&pm_faces[k];w->base=w->hist[PF_DELTA];w->born=w->fresh=0;w->reject=8;w->active_dt=dt;
  }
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
   Kt=pm_tanasawa_coefficient(pm_reference_rhov(p->Ts),PM_HFG,p->Ts,PM_RV,PM_ACCOMMODATION);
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
  p->udm[51]=p->gz;p->udm[52]=p->tz;p->udm[53]=p->normal_ok;
  p->udm[PC_MAC]=p->macro;p->udm[PC_ML_RAW]=p->mlraw;
  p->udm[PC_ML]=p->ml;p->udm[PC_TOTAL]=p->macro+p->ml;
  p->udm[PC_LIMIT]=p->factor;p->udm[PC_CO]=p->co;
  p->udm[PC_QML]=p->energy;p->udm[PC_CONNECTED]=p->connected;
  p->udm[PC_TIME]=when;p->udm[PC_PABS]=p->p;
  p->udm[PC_TSAT]=p->Ts;p->udm[PC_KAPPA]=p->kappa;
  p->udm[PC_RHOV_SAT]=pm_reference_rhov(p->Ts);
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
  if(!pm_history_config(w,resume))return;
  if(w->hist[PF_SIGNATURE]!=(PM_HISTORY_SIGNATURE)) {pm_die("Resume history signature missing/wrong model; never silently initialize.");return;}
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
 if(tmax-tmin>1.0e-12||fabs(CURRENT_TIME-tmax)>1.0e-12) {
  char detail[256];
  snprintf(detail,sizeof(detail),"%s HISTORY-TIME current=%.17g min=%.17g max=%.17g gap=%.9g spread=%.9g step=%d dt=%.9g; reload ACCEPTED data, never rewrite history time.",
   PM_RELEASE_BUILD,(double)CURRENT_TIME,tmin,tmax,(double)CURRENT_TIME-tmax,tmax-tmin,N_TIME,(double)CURRENT_TIMESTEP);
  pm_die(detail);return;
 }
 pm_last_commit=tmax;pm_geometry_fields();
 pm_cache_step=-1;pm_physics_update(d,(double)CURRENT_TIME,N_TIME,(double)CURRENT_TIMESTEP);
 if(pm_rank()==0) Message("[PM-P] model=%d %s; cells=%d, physical wall faces=%d, time=%.12g. PARALLEL reference.\n",
  PM_MODEL_KIND,resume?"RESUMED":"NEW HISTORY",pm_nc,pm_nf,(double)CURRENT_TIME);
}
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
 pm_geometry_fields();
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
static void pm_deposit_bridge_births(void)
{
 int i,k,births=0;double cap,scale;
 pm_geometry_fields();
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
    w->base*=scale;
    if(w->base<=PM_DRY_DELTA){
     w->base=w->hist[PF_DELTA];w->trial=w->base;w->born=w->fresh=0;
     w->active_dt=pm_cache_dt;w->reject=8;
    }else{w->trial=w->base;w->fresh=0;births++;}
    /* qfilm/qraw remain zero: this tag did not evaporate in this interval. */
   }
  }
 }
 if(pm_rank()==0&&births)Message("[PM FINAL] first frozen interval: %d newly swept faces tagged at accepted end; evaporation begins NEXT interval. No retroactive phase/heat source.\n",births);
}
static void pm_check_phase_ledger(void)
{
 int i;double mass=0.0,film=0.0,power=0.0,inventory=0.0,tol;
 for(i=0;i<pm_nc;i++)mass+=pm_cells[i].ml*pm_cells[i].V*pm_cache_dt;
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  if(fabs(p->rl-w->hist[PF_RHOL])>1.0e-8*p->rl){
   pm_die("Liquid density changed at accepted endpoint; film mass is not defined for variable density.");return;
  }
  film+=pm_max(0.0,w->base-w->trial)*p->rl*w->A;
  power+=w->qfilm*w->A;
  inventory+=pm_max(w->base,w->trial)*p->rl*w->A;
 }
 tol=1.0e-30+64.0*DBL_EPSILON*inventory+1.0e-8*pm_max(fabs(mass),fabs(film));
 if(!pm_finite(mass)||!pm_finite(film)||fabs(mass-film)>tol||
    !pm_finite(power)||fabs(mass-power*pm_cache_dt/PM_HFG)>tol)
  pm_die("Phase mass / film depletion / latent-heat identity failed; history NOT committed.");
}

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
 Message("[PM] t=%.12g macro=%.9g " PM_MASS_UNIT " ml=%.9g " PM_MASS_UNIT " Qml=%.9g " PM_HEAT_UNIT " taggedM=%.9g " PM_INVENTORY_UNIT " evapCum=%.9g " PM_INVENTORY_UNIT " transportUntag=%.9g " PM_INVENTORY_UNIT " rewetUntag=%.9g " PM_INVENTORY_UNIT " active=%d new=%d\n",
  (double)CURRENT_TIME,mac*PM_INTEGRAL_FACTOR,ml*PM_INTEGRAL_FACTOR,Q*PM_INTEGRAL_FACTOR,M*PM_INTEGRAL_FACTOR,
  E*PM_INTEGRAL_FACTOR,L*PM_INTEGRAL_FACTOR,R*PM_INTEGRAL_FACTOR,active,born);
 Message("[PM] rejection codes 1..9: %d %d %d %d %d %d %d %d %d; see README.\n",
  reject[1],reject[2],reject[3],reject[4],reject[5],reject[6],reject[7],reject[8],reject[9]);
 Message("[PM] tag-ledger deposited-minus-evap-loss-return-remaining = %.9g " PM_INVENTORY_UNIT "; lost/deposited=%.6g\n",
  (D-E-L-R-M)*PM_INTEGRAL_FACTOR,D>0.0?L/D:0.0);
 Message("[PM-P FINAL HEAT] last accepted-state coupling: net=%.9g " PM_HEAT_UNIT " throughput=%.9g " PM_HEAT_UNIT " max|Tfinal-Tref|=%.9g K; UDM46=reference,47=K,48=Tref,49=end-state source,50=dT.\n",
  pm_heat_net_W,pm_heat_throughput_W,pm_heat_max_dT);
#if PM_TSAT_MODE == 1
 {
  double lo=DBL_MAX,hi=-DBL_MAX,tlo,thi;
  for(i=0;i<pm_nc;i++){lo=pm_min(lo,pm_cells[i].p);hi=pm_max(hi,pm_cells[i].p);}
  tlo=pm_tsat_pressure(lo);thi=pm_tsat_pressure(hi);
  Message("[PM FINAL SAT] fixed %.9g K; pabs range %.9g..%.9g Pa; pressure-law Tsat %.9g..%.9g K (diagnostic ONLY, negative=outside correlation).\n",(double)PM_TSAT_CONST,lo,hi,tlo,thi);
 }
#endif
 pm_gross_report();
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
   w->hist[PF_UNUSED28]=w->hist[PF_UNUSED29]=0.0;
   w->hist[PF_STATS_TIME]=CURRENT_TIME;
   w->hist[PF_Q]=w->qfilm;w->hist[PF_TW]=w->Tw;
   w->hist[PF_SPEED]=w->speed;w->hist[PF_RM]=w->Rm;
   w->hist[PF_CA]=w->Ca;w->hist[PF_REJECT]=w->reject;
  }
 }
 pm_last_commit=CURRENT_TIME;
 /* Automatic reporting is in the successful outer commit. */
}
#endif

#endif
#endif

DEFINE_ADJUST(pmf_tanasawa_3d_update,domain)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_update(domain);
#endif
}
DEFINE_LINEARIZED_MASS_TRANSFER(pmf_tanasawa_3d_transfer,c,t,fi,fsi,ti,tsi,lf,lt)
{
 (void)fsi;(void)tsi;
#if !RP_HOST
 return pm_transfer(c,t,fi,ti,lf,lt);
#else
 if(lf)*lf=0.0;if(lt)*lt=0.0;return 0.0;
#endif
}
DEFINE_SOURCE(pmf_tanasawa_3d_heat,c,t,dS,eqn)
{
 dS[eqn]=0.0;
#if !RP_HOST
 return pm_energy(c,t,&dS[eqn]);
#else
 return 0.0;
#endif
}
DEFINE_PROFILE(pmf_tanasawa_3d_zero_heat_fluid,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,0);
#endif
}
DEFINE_PROFILE(pmf_tanasawa_3d_zero_heat_solid,t,i)
{
#if !RP_HOST
 pm_heat_profile(t,i,1);
#endif
}
DEFINE_EXECUTE_AT_END(pmf_tanasawa_3d_commit)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_commit();
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_3d_start)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_start(Get_Domain(1),0);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_3d_resume)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_start(Get_Domain(1),1);
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_3d_report)
{
#if !RP_HOST
 if(!pm_gate("report callback status"))return;
 pm_report();
#endif
}

/* Run while paused BETWEEN accepted time steps, after matching preparation.
 * Verification is collective; source callbacks NEVER call these routines. */

DEFINE_ON_DEMAND(pmf_tanasawa_3d_fast_profile)
{
#if !RP_HOST
 if(!pm_gate("FAST profile status"))return;
 pm_fast_profile_print();
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_3d_fast_profile_reset)
{
#if !RP_HOST
 if(!pm_gate("FAST profile reset status"))return;
 pm_fast_profile_clear();
#endif
}
DEFINE_ON_DEMAND(pmf_tanasawa_3d_fast_verify)
{
 pm_pressure_sync();
#if !RP_HOST
 pm_fast_verify(Get_Domain(1));
#endif
}

/* Automatic file-read callbacks invalidate RAM ONLY; synchronized OnDemand
 * start/resume rebuilds the mesh and verifies persistent face history. */
DEFINE_EXECUTE_AFTER_CASE(pmf_tanasawa_3d_after_case,libname)
{
 (void)libname;
#if !RP_HOST
 pm_invalidate_runtime();
#endif
}
DEFINE_EXECUTE_AFTER_DATA(pmf_tanasawa_3d_after_data,libname)
{
 (void)libname;
#if !RP_HOST
 pm_invalidate_runtime();
#endif
#if RP_HOST || !RP_NODE
 Message("[PM FINAL] %s data read: RAM invalidated. Set dt, then execute matching *_resume. Failed-step fields are NOT accepted history.\n",PM_RELEASE_BUILD);
#endif
}
DEFINE_EXECUTE_ON_LOADING(pmf_tanasawa_3d_version,libname)
{
#if RP_HOST || !RP_NODE
 Message("[PM FINAL] %s library=%s geometry=%d model=%d signature=%.0f; file=%s built=%s %s\n",
  PM_RELEASE_BUILD,libname,PM_GEOMETRY,PM_MODEL_KIND,(double)PM_HISTORY_SIGNATURE,__FILE__,__DATE__,__TIME__);
#else
 (void)libname;
#endif
}

