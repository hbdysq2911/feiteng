#ifndef PM_INTERFACE_HEAT_H
#define PM_INTERFACE_HEAT_H

#include <float.h>
#include <math.h>

#define PM_IH_MAX_VERTICES 16
typedef struct {double x,r;} PMIHPoint;
typedef struct {PMIHPoint a,b;} PMIHSegment;
typedef struct {double TI,flux,heat,closure_error;} PMIHHeat;

/* Meridional integrals use one radian consistently with Fluent C_VOLUME.
 * Vertices must be sorted around a convex leaf's interior point. */
static double pm_ih_volume(const PMIHPoint *p,int n)
{
 double integral=0.0;
 int i;
 for(i=1;i+1<n;i++){
  double cross=(p[i].x-p[0].x)*(p[i+1].r-p[0].r)-(p[i].r-p[0].r)*(p[i+1].x-p[0].x);
  integral+=cross*(p[0].r+p[i].r+p[i+1].r)/6.0;
 }
 return fabs(integral);
}

static double pm_ih_area(PMIHSegment s)
{
 double dx=s.b.x-s.a.x,dr=s.b.r-s.a.r;
 return 0.5*(s.a.r+s.b.r)*sqrt(dx*dx+dr*dr);
}

static PMIHPoint pm_ih_interpolate(PMIHPoint a,PMIHPoint b,double t)
{
 PMIHPoint result={a.x+t*(b.x-a.x),a.r+t*(b.r-a.r)};
 return result;
}

/* Kinetic law at the geometric host cell. No temperature reconstruction. */
static int pm_ih_cell_heat(double T,double Ts,double hfg,double K,PMIHHeat *out)
{
 if(!isfinite(T)||!isfinite(Ts)||!isfinite(hfg)||!isfinite(K)||
    T<=0.0||Ts<=0.0||hfg<=0.0||K<=0.0)return 0;
 out->TI=T;
 out->flux=K*(T-Ts);
 out->heat=out->flux*hfg;
 out->closure_error=0.0; /* legacy two-sided heat residual is not defined */
 return isfinite(out->heat);
}
#endif
