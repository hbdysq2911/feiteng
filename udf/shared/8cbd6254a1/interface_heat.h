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

/* q = Gl(Tl-Ti)+Gv(Tv-Ti) = hfg*j, signed evaporation positive.
 * Kinetic mode solves j=K(Ti-Tsat). Stefan mode is its K->infinity limit.
 * Compute flux without subtracting two nearly equal temperatures. */
static int pm_ih_heat(double Tl,double Tv,double Ts,double Gl,double Gv,double hfg,
 double K,int kinetic,PMIHHeat *out)
{
 double heat_eq,delta;
 if(!isfinite(Tl)||!isfinite(Tv)||!isfinite(Ts)||!isfinite(Gl)||!isfinite(Gv)||
    !isfinite(hfg)||Tl<=0.0||Tv<=0.0||Ts<=0.0||Gl<=0.0||Gv<=0.0||hfg<=0.0||
    (kinetic&&(!isfinite(K)||K<=0.0))) return 0;
 heat_eq=Gl*(Tl-Ts)+Gv*(Tv-Ts);
 delta=kinetic?heat_eq/(Gl+Gv+hfg*K):0.0;
 out->TI=Ts+delta;
 out->heat=kinetic?hfg*K*delta:heat_eq;
 out->flux=out->heat/hfg;
 out->closure_error=heat_eq-(Gl+Gv)*delta-out->heat;
 return isfinite(out->TI)&&isfinite(out->flux)&&isfinite(out->closure_error);
}
#endif
