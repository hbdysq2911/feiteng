/* R1 geometry only. dp_seed_targets writes targets to reserved TEMPORARY
 * UDMs, without modifying solved fields. Apply once using native Patch before
 * start; a caller must synchronize density histories after patch. */
#include "udf.h"
#include "sg.h"
#include "sg_mphase.h"
#include "simplex.h"
#include "r1_config.h"
#if !RP_HOST
static double cap_level(const double p[3],double cx,double yc,double rad){
 double dx=p[0]-cx,h=fmax(p[1]-yc,0.);
 return sqrt(dx*dx+h*h+p[2]*p[2])-rad;
}
/* Longest edge bisection, exact simplex clips of the terminal linear field.
 * The lower half continues into the pit, not a second spherical cap. */
static double cap_fraction(double pt[4][3],int n,double cx,double yc,double rad,int level){
 int i,j,k,a=0,b=1,inside=0;
 double f[4],mn=1.,D=0.,saved[3],mid[3],q,v;
 for(i=0;i<n;i++){
  f[i]=cap_level(pt[i],cx,yc,rad);mn=fmin(mn,f[i]);inside+=(f[i]<=0.);
  for(j=0;j<i;j++){
   double z=0.;for(k=0;k<3;k++){double u=pt[i][k]-pt[j][k];z+=u*u;}
   if(z>D){D=z;a=i;b=j;}
  }
 }
 if(inside==n)return 1.;
 if(mn>0.&&mn*mn>D)return 0.;
 if(!level){
  double df;
  b7_sort(f,n);return b7_fraction(f,n,0.,&df);
 }
 for(k=0;k<3;k++){saved[k]=pt[a][k];mid[k]=.5*(pt[a][k]+pt[b][k]);pt[a][k]=mid[k];}
 q=cap_fraction(pt,n,cx,yc,rad,level-1);
 for(k=0;k<3;k++){pt[a][k]=saved[k];saved[k]=pt[b][k];pt[b][k]=mid[k];}
 v=cap_fraction(pt,n,cx,yc,rad,level-1);
 for(k=0;k<3;k++)pt[b][k]=saved[k];
 return .5*(q+v);
}
#endif
DEFINE_ON_DEMAND(dp_seed_targets)
{
#if !RP_HOST
 Domain *d=Get_Domain(1);Thread *t;cell_t c;int bad=0,j,k;
 const double angle=50.*3.141592653589793/180.,slope=tan(15.*3.141592653589793/180.);
 const double h=(.00005+.00045*tan(.5*angle))/(1.+slope*tan(.5*angle));
 const double rad=(.00045-h*slope)/sin(angle),yc=-.00005-rad;
 real volume1=0.,volume2=0.;
 if(!Data_Valid_P()||N_UDM<72||fabs(CURRENT_TIME-.1)>1.e-10){
  Error("dp_seed_targets requires the 100 ms all-liquid reset checkpoint and 72 UDMs.\n");return;
 }
 thread_loop_c(t,d){
  if(PARENT_CELL_THREAD_P(t))continue;
  if(SOLID_THREAD_P(t)){
   begin_c_loop_int(c,t){if(fabs(C_T(c,t)-378.15)>1.e-7)bad++;}end_c_loop_int(c,t)
  }
  if(!FLUID_THREAD_P(t))continue;
  begin_c_loop_int(c,t){
   double a=0.,pt[4][3]={{0.}};
   int zone=THREAD_ID(t);
   if(fabs(C_VOF(c,THREAD_SUB_THREAD(t,1)))>1.e-12){bad++;continue;}
   if(zone==179||zone==152){
    double cx=(zone==179?-.5:.5)*R1_PITCH_M;
    if(C_NNODES(c,t)!=ND_ND+1){bad++;continue;}
    for(j=0;j<=ND_ND;j++){
     Node *nd=C_NODE(c,t,j);for(k=0;k<ND_ND;k++)pt[j][k]=NODE_COORD(nd)[k];
     if(fabs(pt[j][0]-cx)>.000451||pt[j][1]>1.e-9||pt[j][1]<-.00100001)bad++;
    }
    a=cap_fraction(pt,ND_ND+1,cx,yc,rad,12);
    if(zone==179)volume1+=a*C_VOLUME(c,t);else volume2+=a*C_VOLUME(c,t);
   }else if(zone!=206)bad++;
   if(!isfinite(a)||a<0.||a>1.)bad++;
   C_UDMI(c,t,63)=a;
   C_UDMI(c,t,62)=C_P(c,t)+a*(ND_ND-1)*.05891/rad;
   {
    double liquid=(1.-a)*998.2*4182.,vap=a*.5542*2014.;
    C_UDMI(c,t,60)=(liquid*C_T(c,t)+vap*373.12429580541163)/(liquid+vap);
   }
  }end_c_loop_int(c,t)
 }
#if RP_NODE
 bad=PRF_GISUM1(bad);volume1=PRF_GRSUM1(volume1);volume2=PRF_GRSUM1(volume2);
#endif
 if(bad||!(volume1>0.&&volume2>0.)){Error("R1 seed rejected. Inspect clock, pitch, VOF, copper temperature and simplex type.\n");return;}
 Message0("[R1-SEED] targets only, pitch_m=%.12g radius_m=%.12g left=%.14g right=%.14g pressure_jump_Pa=%.12g\n",R1_PITCH_M,rad,volume1,volume2,(ND_ND-1)*.05891/rad);
#endif
}
