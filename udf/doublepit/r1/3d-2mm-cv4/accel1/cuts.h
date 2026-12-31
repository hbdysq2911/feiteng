/* Geometric PLIC per mixed cell, unit depth in plane, tetrahedra in space. */
#if PM_DIM==2
static double cut_area(PMCell *p){
 double lo=1.e99,hi=-1.e99,dist[PM_IH_MAX_VERTICES],len=0;
 int k,n=p->ih_npolygon,step;
 for(k=0;k<n;k++){
  PMIHPoint a=p->ih_polygon[k];
  dist[k]=-((a.x-p->x)*p->nx+(a.r-p->y)*p->ny)/p->h;
  lo=fmin(lo,dist[k]);hi=fmax(hi,dist[k]);
 }
 for(step=0;step<44;step++){
  double m=.5*(lo+hi),x[PM_IH_MAX_VERTICES+4],y[PM_IH_MAX_VERTICES+4];
  double area=0,px=0,py=0;
  int cnt=0,hit=0;
  for(k=0;k<n;k++){
   int j=(k+1)%n;
   PMIHPoint a=p->ih_polygon[k],b=p->ih_polygon[j];
   if(dist[k]<=m){x[cnt]=a.x-p->x;y[cnt++]=a.r-p->y;}
   if((dist[k]<=m)!=(dist[j]<=m)){
    double t=(m-dist[k])/(dist[j]-dist[k]);
    x[cnt]=a.x-p->x+t*(b.x-a.x);y[cnt]=a.r-p->y+t*(b.r-a.r);
    if(hit++)len=hypot(px-x[cnt],py-y[cnt]);
    px=x[cnt];py=y[cnt];cnt++;
   }
  }
  for(k=0;k<cnt;k++){int j=(k+1)%cnt;area+=x[k]*y[j]-x[j]*y[k];}
  if(.5*fabs(area)<p->av*p->V)lo=m;else hi=m;
 }
 return len;
}
#else
/* Only the normal for the macroscopic area is changed. Film curvature,
 * contact angles, Fluent advection normals and diagnostic gradients are untouched.
 * No sphere, radius, thermal samples, empirical area factor or source clip. */
#include "pit_lvira.h"
static int cv_calls,cv_fallback,cv_unchanged;
static double cv_fitted,cv_hits,cv_checks,cv_wide_fail,cv_seed_fail;

/* Current-state, unweighted LS gradient on the same complete 3-ring stencil.
 * Center the equations at the host, scaling coordinates by a common length.
 * Rank loss keeps the standard gradient. This is only a starting direction:
 * no spatial filtering of fractions and no old orientation or area. */
static int cv_ls_direction(int m,const double (*X)[12],const double *a,double *n){
 double mat[3][3]={{0.}},rhs[3]={0.},v[3],x[3],c[3],det,scale=0.,trace;
 int j,k,l;
 for(j=0;j<12;j++)scale+=X[0][j]*X[0][j];
 if(m<4||!(scale>0.))return 0;
 scale=1./sqrt(scale);
 for(j=1;j<m;j++){
  for(k=0;k<3;k++){
   v[k]=0.;
   for(l=0;l<4;l++)v[k]+=X[j][3*l+k]-X[0][3*l+k];
   v[k]*=.25*scale;
  }
  for(k=0;k<3;k++){
   rhs[k]+=v[k]*(a[0]-a[j]);
   for(l=0;l<3;l++)mat[k][l]+=v[k]*v[l];
  }
 }
 trace=mat[0][0]+mat[1][1]+mat[2][2];
 cv_cross(mat[1],mat[2],c);det=cv_dot(mat[0],c);
 if(!(det>1.e-13*trace*trace*trace))return 0;
 x[0]=cv_dot(c,rhs)/det;
 cv_cross(mat[2],mat[0],c);x[1]=cv_dot(c,rhs)/det;
 cv_cross(mat[0],mat[1],c);x[2]=cv_dot(c,rhs)/det;
 if(!cv_unit(x)||!(cv_dot(x,x)>.999999999))return 0;
 for(k=0;k<3;k++)n[k]=x[k];
 return 1;
}

/* Match the host fraction exactly for both fits. Third-ring volumes give
 * a current-state initial direction for the two-ring minimization.
 * Never carry a normal, surface area or volume fraction between VOF states. */
static double cut_area(PMCell *p){
 double X[CV_MAX][12],a[CV_MAX],d[4],n[3]={-p->nx,-p->ny,-p->nz};
 int i,j,k,idx[CV_MAX],start=0,count=1,last,depth,fail=0,it,inner=0;
 idx[0]=(int)(p-pm_cells);cv_calls++;
 for(depth=0;depth<3&&!fail;depth++){
  if(depth==2)inner=count;
  last=count;
  for(i=start;i<last&&!fail;i++){
   const PMCell *c=&pm_cells[idx[i]];
   for(j=0;j<c->nn;j++){
    int v=pm_neighbors[c->off+j];
    if(!pm_cells[v].fluid)continue;
    for(k=0;k<count&&idx[k]!=v;k++){}
    if(k!=count)continue;
    if(count==CV_MAX){fail=1;break;}
    idx[count++]=v;
   }
  }
  start=last;
 }
 for(i=0;i<count;i++){
  const PMCell *q=&pm_cells[idx[i]];
  a[i]=q->av;
  for(j=0;j<4;j++){
   X[i][3*j]=q->xyz[j][0]-p->x;
   X[i][3*j+1]=q->xyz[j][1]-p->y;
   X[i][3*j+2]=q->xyz[j][2]-p->z;
  }
 }
 if(!fail){
  if(!cv_ls_direction(count,X,a,n))cv_seed_fail++;
  it=cv_normal(count,X,a,n);
  if(it<0||!pm_finite(cv_dot(n,n))||fabs(cv_dot(n,n)-1.)>1.e-9){
   cv_wide_fail++;n[0]=-p->nx;n[1]=-p->ny;n[2]=-p->nz;
  }
 }else cv_wide_fail++;
 /* Excessive HN degree: use the complete inner set only, never a partial ring. */
 it=(inner<4)?-1:cv_normal(inner,X,a,n);
 if(it<0||!pm_finite(cv_dot(n,n))||fabs(cv_dot(n,n)-1.)>1.e-9){
  cv_fallback++;n[0]=-p->nx;n[1]=-p->ny;n[2]=-p->nz;
 }else if(!it)cv_unchanged++;
 for(j=0;j<4;j++)d[j]=cv_dot(X[0]+3*j,n);
 return b7_interface(d,4,p->av,p->V);
}
#endif
static int pm_ih_reconstruct(void){
 int i;
 cv_calls=cv_fallback=cv_unchanged=0;
 pm_ih_patch_count=pm_ih_cut_rejected=0;
 /* Ordered membership depends only on fixed wall adjacency and exact VOF. */
 if(cv_list_valid)return 1;
 pm_source_count=0;
 for(i=0;i<pm_nc;i++){
  PMCell *p=&pm_cells[i];
  if(p->heat_required||(p->av>1.e-5&&p->av<1.-1.e-5))pm_source_cells[pm_source_count++]=i;
 }
 cv_list_valid=1;
 return 1;
}
static int pm_ih_evaluate_cell(double dt){
 double Ts=PM_TSAT_CONST,K=pm_tanasawa_coefficient(pm_reference_rhov(Ts),PM_HFG,Ts,PM_RV,PM_ACCOMMODATION);
 int k;
 for(k=0;k<pm_source_count;k++){
  PMCell *p=&pm_cells[pm_source_cells[k]];
  PMIHHeat heat;double A,eta=0.,area,rate;int j;
  if(!(p->av>1.e-5&&p->av<1.-1.e-5))continue;
  if(p->ga<=1.){pm_ih_cut_rejected++;continue;}
  /* cv_area is cleared on ANY alpha-field change or topology rebind.
   * Recheck the first reuse against the uncached geometric cut. The
   * effective film coverage, heat flux and mass rate are never cached. */
  if(p->cv_area>0.){
   A=p->cv_area;
   if(!p->cv_checked){
    double check=cut_area(p);
    if(check!=A){pm_die("CV4 area cache mismatch.");return 0;}
    p->cv_checked=1;cv_checks+=1.;
   }else cv_hits+=1.;
  }else{
   A=cut_area(p);p->cv_area=A;cv_fitted+=1.;
  }
  if(!(A>0)||!pm_finite(A)){pm_die("PLIC area invalid.");return 0;}
  pm_ih_patch_count++;
  for(j=p->first;j>=0;j=pm_faces[j].next)
   if(pm_faces[j].thermal)eta=fmax(eta,pm_faces[j].film_duration/dt);
  area=A*(1.-eta);
  pm_ih_shadow_area+=A-area;
  p->udm[PC_IH_GEOM]=A/p->V;
  if(area<=0)continue;
  if(!pm_ih_cell_heat(p->T,Ts,PM_HFG,K,&heat)){pm_die("Interface temperature invalid");return 0;}
  rate=heat.flux*area/p->V;
  p->macro=rate;
  if(rate>0.){p->ih_pos=rate;pm_closure_audit.evap+=rate*p->V;}
  else{p->ih_neg=-rate;pm_closure_audit.cond-=rate*p->V;}
  p->udm[PC_IH_ACTIVE]=area/p->V;p->udm[PC_IH_TI]=area/p->V*p->T;p->udm[PC_IH_TSAT]=area/p->V*Ts;
  pm_closure_audit.usable+=area;pm_ih_heat_W+=heat.heat*area;
 }
 return 1;
}
/* Discrete connected-component detachment monitor, does not edit alpha. */
static void dp_watch(void){
 int i,j,head,tail,attached=0,free_count=0;
 double volume=0,largest=0;
 if(pm_rank()!=0)return;
 if(!pm_ih_labels)pm_ih_labels=(int*)calloc(pm_nc,sizeof(int));
 if(!pm_ih_labels){pm_die("Unable to allocate labels");return;}
 memset(pm_ih_labels,0,sizeof(int)*pm_nc);
 for(i=0;i<pm_nc;i++)if(!pm_ih_labels[i]&&pm_cells[i].av>=.5){
  int wet=0;double size=0;
  pm_ih_labels[i]=1;tail=1;pm_queue[0]=i;
  for(head=0;head<tail;head++){
   PMCell *c=&pm_cells[pm_queue[head]];
   if(c->first>=0||pm_seed_cell(c->zone))wet=1;
   size+=c->av*c->V;
   for(j=0;j<c->nn;j++){
    int v=pm_neighbors[c->off+j];
    if(!pm_ih_labels[v]&&pm_cells[v].av>=.5){pm_ih_labels[v]=1;pm_queue[tail++]=v;}
   }
  }
  volume+=size;
  if(tail>=8){if(wet)attached++;else{free_count++;largest=fmax(largest,size);}}
 }
 Message("[DP] step=%lld attached=%d detached=%d largest=%.14g total50=%.14g patches=%d degenerate=%d\n",(long long)N_TIME,attached,free_count,largest,volume,pm_ih_patch_count,pm_ih_cut_rejected);
}
