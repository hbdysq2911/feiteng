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

