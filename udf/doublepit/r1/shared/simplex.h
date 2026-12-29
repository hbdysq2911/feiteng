/* Volume below a cutting plane and its derivative. Input = signed vertex
 * distances. Areas are physical iff the projecting normal has unit length.
 * Repeated knots (cuts parallel to edges and faces) require no jitter. */
#ifndef B7_SIMPLEX_H
#define B7_SIMPLEX_H
#include <math.h>
static void b7_sort(double *s,int n) {
 int i,j;
 for(i=1;i<n;i++){double a=s[i];for(j=i;j>0&&s[j-1]>a;--j)s[j]=s[j-1];s[j]=a;}
}
static double b7_fraction(const double *s,int n,double t,double *df){
 double x,y;
 *df=0.;
 if(t<=s[0])return 0.;
 if(t>=s[n-1])return 1.;
 if(t<s[1]){
  x=t-s[0];y=x/(s[1]-s[0])*(x/(s[2]-s[0]));
  if(n==4)y*=x/(s[3]-s[0]);
  *df=(n-1)*y/x;return y;
 }
 if(n==3||t>=s[2]){
  x=s[n-1]-t;y=x/(s[n-1]-s[0])*(x/(s[n-1]-s[1]));
  if(n==4)y*=x/(s[3]-s[2]);
  if(x>0.)*df=(n-1)*y/x;
  return 1.-y;
 }
 /* 2-2 split into three sub-tetrahedra, in barycentric coordinates */
 {
  double a=1./(s[2]-s[0]),b=1./(s[3]-s[0]),c=1./(s[2]-s[1]),d=1./(s[3]-s[1]);
  double u=(t-s[0])*a,v=(t-s[0])*b,w=(t-s[1])*c,q=(t-s[1])*d;
  *df=a*v*(1.-w)+b*(u*(1.-w)+w*(1.-q))+c*((1.-u)*v+(1.-v)*q)+d*(1.-v)*w;
  return u*v+(1.-u)*v*w+(1.-v)*w*q;
 }
}
static double b7_interface(double *s,int n,double alpha,double volume){
 double lo,hi,t,df=0.;
 int i;
 b7_sort(s,n);lo=s[0];hi=s[n-1];
 if(!(hi>lo&&alpha>0.&&alpha<1.&&volume>0.))return 0.;
 for(i=0;i<48;i++){
  t=lo+.5*(hi-lo);
  if(b7_fraction(s,n,t,&df)<alpha)lo=t;else hi=t;
 }
 return df*volume;
}
#endif
