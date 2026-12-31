/* Offline cut-area test. The generated header contains the CV4 math routines,
 * copied at run time from the exact UDF under test, without Fluent dependencies. */
int _fltused=0;
/* Standalone DLL without the MSVC CRT. Leaf loop for compiler-generated copies. */
void *memcpy(void *dst,const void *src,__SIZE_TYPE__ count){
  volatile unsigned char *d=dst;
  const unsigned char *s=src;
  while(count--)*d++=*s++;
  return dst;
}
#define sqrt __builtin_sqrt
#define fabs __builtin_fabs
#define DBL_MIN __DBL_MIN__
#define DBL_MAX __DBL_MAX__
#define DBL_EPSILON __DBL_EPSILON__
#define pm_finite __builtin_isfinite
#define API __declspec(dllexport)
enum {PM_GEO_OK=1, PM_GEO_SINGULAR=0, PM_GEO_INVALID=-1};
typedef struct {
  double x,y,z, nx,ny,nz, av,V, xyz[4][3];
  int off,nn,fluid;
} PMCell;
#include "cv4_actual.h"

API int rowbytes(void) { return sizeof(PMCell); }

/* Assemble one cell's four vertices from its triangular faces. Build an
 * adjacency graph of fluid-fluid faces, ordered by the UDF's zone/x/y/z key. */
API int topology(PMCell *p, int *nb, int *vi, int nc, int nf, const int *c0,
                 const int *c1, const int *fn, const double *node,
                 const double *ctr, const double *volume, const int *key) {
  int i,j,k,s,v;
  for(i=0;i<nc;i++) {
    p[i].x=ctr[3*i];p[i].y=ctr[3*i+1];p[i].z=ctr[3*i+2];
    p[i].V=volume[i];p[i].fluid=1;p[i].off=4*i;p[i].nn=0;
  }
  for(i=0;i<nf;i++) for(s=0;s<2;s++){
    int h=s?c1[i]:c0[i], q=s?c0[i]:c1[i];
    if(h<0) continue;
    if(h>=nc||q>=nc||q==h) return 1;
    for(j=0;j<3;j++){
      v=fn[3*i+j];
      for(k=0;k<4 && vi[4*h+k]>=0 && vi[4*h+k]!=v;k++) {}
      if(k==4) return 2;
      vi[4*h+k]=v;
    }
    if(q<0) continue;
    if(p[h].nn>=4) return 3;
    for(j=p[h].nn++; j>0 && key[nb[4*h+j-1]]>key[q]; j--) nb[4*h+j]=nb[4*h+j-1];
    nb[4*h+j]=q;
  }
  for(i=0;i<nc;i++) for(j=0;j<4;j++){
    if(j && j<p[i].nn && nb[4*i+j]==nb[4*i+j-1])return 4;
    v=vi[4*i+j];
    if(v<0)return 5;
    for(k=0;k<3;k++) p[i].xyz[j][k]=node[3*v+k];
  }
  return 0;
}

/* Same 1/r^2 gradient system and column-by-column weights as model.c.
 * Evaluate only at candidate hosts. No other cell's normal is needed here. */
static double normal(PMCell *p, const PMCell *cells, const int *nb) {
  double A[3][3]={{0}},b[3]={1.,0.,0.},g[3],u[3]={0.},d[4][3],rr[4],w,norm;
  int n,k,l;
  p->nx=p->ny=p->nz=0.;
  if(p->nn<3)return 0.;
  for(n=0;n<p->nn;n++){
    const PMCell *q=cells+nb[p->off+n];
    d[n][0]=q->x-p->x;d[n][1]=q->y-p->y;d[n][2]=q->z-p->z;
    rr[n]=cv_dot(d[n],d[n]);
    if(rr[n]<=1.e-30)continue;
    w=1./rr[n];
    for(k=0;k<3;k++)for(l=0;l<3;l++)A[k][l]+=w*d[n][k]*d[n][l];
  }
  if(pm_geo_solve_sym(3,A,b,g,1.e-10,0)!=1)return 0.;
  for(n=0;n<p->nn;n++){
    if(rr[n]<=1.e-30)continue;
    for(k=0;k<3;k++)b[k]=d[n][k]/rr[n];
    if(pm_geo_solve_sym(3,A,b,g,1.e-10,0)!=1)return 0.;
    for(k=0;k<3;k++)u[k]+=g[k]*(cells[nb[p->off+n]].av-p->av);
  }
  norm=sqrt(cv_dot(u,u));
  if(norm>1.){p->nx=u[0]/norm;p->ny=u[1]/norm;p->nz=u[2]/norm;}
  return norm;
}

API int prepare(int n, PMCell *cells, const int *nb, const double *a, double *ga, int *active) {
  int i,m=0;
  for(i=0;i<n;i++)cells[i].av=a[i];
  for(i=0;i<n;i++) if(a[i]>1.e-5 && a[i]<1.-1.e-5){
    ga[i]=normal(&cells[i],cells,nb);
    if(ga[i]>1.) active[m++]=i;
  }
  return m;
}

/* Read-only input snapshot. Each host is visited exactly once in a sweep.
 * Diagnostics and area are stored at disjoint indices; no global reduction. */
API void sweep(int n,const int *active,const PMCell *cells,const int *nb,
               double *aov,int *diag) {
  for(int j=0;j<n;j++){
    int i=active[j];
    aov[i]=cut_area(cells+i,cells,nb,diag+5*i)/cells[i].V;
  }
}
