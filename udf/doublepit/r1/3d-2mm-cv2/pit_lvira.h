/* Local volume matching on a tetrahedral stencil. Inspired by the
 * constrained least-squares reconstruction of Kromer, Leotta and Bothe
 * (arXiv:2112.12714). This implementation uses a compact face graph,
 * angular finite differences and a backtracking Gauss-Newton iteration.
 * Neither VOF nor T is written. Only the reconstructed cut orientation changes.
 * X[j] is a flat array of 4*3 coordinates, translated by the host centroid.
 * Cell 0 is the host, alpha[0] must be strictly between zero and one. */
#ifndef PIT_LVIRA_H
#define PIT_LVIRA_H
#include "simplex.h"
#define CV_MAX 64
static double cv_dot(const double *a,const double *b){
 return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
static void cv_cross(const double *a,const double *b,double *c){
 c[0]=a[1]*b[2]-a[2]*b[1];c[1]=a[2]*b[0]-a[0]*b[2];c[2]=a[0]*b[1]-a[1]*b[0];
}
static int cv_unit(double *x){
 double d=sqrt(cv_dot(x,x));
 if(!(d>1.e-20))return 0;
 x[0]/=d;x[1]/=d;x[2]/=d;return 1;
}
static double cv_resid(int m,const double (*X)[12],const double *alpha,const double *n,double *r){
 double d[4],a,b,t,deriv,obj=0.;int i,j;
 for(i=0;i<4;i++)d[i]=cv_dot(X[0]+i*3,n);
 b7_sort(d,4);a=d[0];b=d[3];
 for(j=0;j<38;++j){
  t=.5*(a+b);
  if(b7_fraction(d,4,t,&deriv)<alpha[0])a=t;else b=t;
 }
 t=.5*(a+b);
 for(j=1;j<m;j++){
  for(i=0;i<4;i++)d[i]=cv_dot(X[j]+i*3,n);
  b7_sort(d,4);r[j]=b7_fraction(d,4,t,&deriv)-alpha[j];obj+=r[j]*r[j];
 }
 return obj;
}
static int cv_normal(int m,const double (*X)[12],const double *alpha,double *n){
 const double eps=1.e-5;
 double r[CV_MAX],ru[CV_MAX],rv[CV_MAX],rr[CV_MAX],a[3],u[3],v[3],x[3],y[3],next[3];
 double J,jn,A,B,C,F,G,det,du,dv,t,s1,s2;int it,i,k,ls;
 if(m<4||m>CV_MAX||!(alpha[0]>0.&&alpha[0]<1.)||!cv_unit(n))return -1;
 J=cv_resid(m,X,alpha,n,r);
 for(it=0;it<8 && J>1.e-20;it++){
  a[0]=a[1]=a[2]=0.;a[(n[0]*n[0]<.5)?0:1]=1.;
  cv_cross(n,a,u);if(!cv_unit(u))break;cv_cross(n,u,v);
  for(k=0;k<3;k++){x[k]=n[k]+eps*u[k];y[k]=n[k]+eps*v[k];}
  cv_resid(m,X,alpha,x,ru);cv_resid(m,X,alpha,y,rv);
  A=B=C=F=G=0.;
  for(i=1;i<m;i++){
   s1=(ru[i]-r[i])/eps;s2=(rv[i]-r[i])/eps;
   A+=s1*s1;B+=s1*s2;C+=s2*s2;F+=r[i]*s1;G+=r[i]*s2;
  }
  det=A*C-B*B;
  if(!(det>1.e-12*(A+C)*(A+C)))break;
  du=(B*G-C*F)/det;dv=(B*F-A*G)/det;
  if(du*du+dv*dv<1.e-16)break;
  for(ls=0,t=1.;ls<9;ls++,t*=.5){
   for(k=0;k<3;k++)next[k]=n[k]+t*(du*u[k]+dv*v[k]);
   if(!cv_unit(next))continue;
   jn=cv_resid(m,X,alpha,next,rr);
   if(jn<J){
    for(k=0;k<3;k++)n[k]=next[k];
    for(i=1;i<m;i++)r[i]=rr[i];
    J=jn;break;
   }
  }
  if(ls==9)break;
 }
 return it;
}
#endif
