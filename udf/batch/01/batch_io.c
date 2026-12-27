/* Read-only UDM snapshots and explicit NEW-BRANCH history reset.
 * Global 64 UDM, fixed topology. No field initialization, phase source,
 * history commit or MPI reduction is performed here. Files are rank-local.
 */
#include "udf.h"
#include "sg.h"
#include "sg_mphase.h"
#include <stdio.h>
#include <math.h>
#include <float.h>
#if defined(_WIN32)
#include <process.h>
#else
#include <unistd.h>
#endif

#define BATCH_UDM_COUNT 64
static const int batch_fluid_ids[]={84,138};
static const int batch_solid_ids[]={111};
static const int batch_wall_ids[]={37,40};
static const int batch_shadow_ids[]={5,4};
#define BATCH_PAIR_COUNT 2
#define BATCH_METRIC_FACTOR 6.2831853071795862
#define BATCH_PC_MACRO 27
#define BATCH_PC_FILM 29
#define BATCH_PC_TOTAL 30
#define BATCH_PF_TW 36
#define BATCH_PF_DELTA 20
#define BATCH_PF_RHOL 42
#define BATCH_PF_QFILM 35
#define BATCH_PF_TIME 24

#if !RP_HOST
/* I/O routing only. Every newly loaded library defaults to production paths.
 * This flag never changes any model, field, UDM or accepted history. */
static const char *batch_output_prefix="";
static int batch_rank(void)
{
#if RP_NODE
 return myid;
#else
 return 0;
#endif
}
static int batch_owned(cell_t c,Thread *t)
{
#if RP_NODE
 return C_PART(c,t)==myid;
#else
 (void)c;(void)t;return 1;
#endif
}
static int batch_in(int id,const int *ids,size_t n)
{size_t j;for(j=0;j<n;j++)if(id==ids[j])return 1;return 0;}
static int batch_fluid(Thread *t)
{return batch_in(THREAD_ID(t),batch_fluid_ids,sizeof(batch_fluid_ids)/sizeof(batch_fluid_ids[0]));}
static int batch_solid(Thread *t)
{return batch_in(THREAD_ID(t),batch_solid_ids,sizeof(batch_solid_ids)/sizeof(batch_solid_ids[0]));}
static int batch_storage(Thread *t)
{
 int j;
 if(t==NULL||N_UDM<BATCH_UDM_COUNT||!NNULLP(THREAD_STORAGE(t,SV_UDM_I)))return 0;
 for(j=0;j<BATCH_UDM_COUNT;j++)if(!NNULLP(T_STORAGE_R_XV(t,SV_UDM_I,j)))return 0;
 return 1;
}
/* A zone exists on all ranks, but its empty local thread need not allocate
 * storage. Never inspect field/UDM storage until an owned element exists.
 * Rank-local tracing is flushed before any solver Error or native read. */
static void batch_io_note(const char *stage,Thread *t)
{
 FILE *fp;char name[220];
 snprintf(name,sizeof(name),"%sdiagnostics/udm_io_part%d.log",batch_output_prefix,batch_rank());
 fp=fopen(name,"a");if(!fp)return;
 fprintf(fp,"time=%.17g step=%lld rank=%d stage=%s zone=%d local_int=%lld\n",
  (double)CURRENT_TIME,(long long)N_TIME,batch_rank(),stage,t?THREAD_ID(t):-1,
  t?(long long)THREAD_N_ELEMENTS_INT(t):-1LL);
 fflush(fp);fclose(fp);
}
static int batch_good(double value)
{return value==value&&fabs(value)<=DBL_MAX;}
static int batch_pid(void)
{
#if defined(_WIN32)
 return (int)_getpid();
#else
 return (int)getpid();
#endif
}
static double batch_z(const real *x)
{
#if RP_3D
 return x[2];
#else
 (void)x;return 0.0;
#endif
}
static void batch_header(FILE *fp,const char *header)
{int j;fputs(header,fp);for(j=0;j<BATCH_UDM_COUNT;j++)fprintf(fp,",udm_%d",j);fputc('\n',fp);}
static void batch_cells(Domain *d)
{
 FILE *fp;char name[220];Thread *t,*tv;cell_t c;int j,fluid,have_r,checked;real x[ND_ND];
 snprintf(name,sizeof(name),"%sdiagnostics/udm_cells_s%lld_part%d.csv",batch_output_prefix,(long long)N_TIME,batch_rank());
 fp=fopen(name,"w");if(!fp){Error("batch_export: cannot open cell diagnostics in case working directory.\n");return;}
 batch_header(fp,"time_s,step,rank,cell_zone_id,is_fluid,x_m,y_m,z_m,raw_native_volume,temperature_k,density_kg_m3,density_available,vapor_fraction,gauge_pressure_pa");
 thread_loop_c(t,d){
  fluid=batch_fluid(t);if(!fluid&&!batch_solid(t))continue;
  batch_io_note("cell-zone",t);
  if(THREAD_N_ELEMENTS_INT(t)==0)continue;
  checked=0;have_r=0;tv=NULL;
  begin_c_loop_int(c,t){if(!batch_owned(c,t))continue;
  if(!checked){
  batch_io_note("cell-owned-storage-check",t);
  if(!batch_storage(t)){fclose(fp);Error("batch_export: missing global cell UDM storage.\n");return;}
  if(!NNULLP(THREAD_STORAGE(t,SV_T))){fclose(fp);Error("batch_export: missing native temperature storage.\n");return;}
  have_r=NNULLP(THREAD_STORAGE(t,SV_DENSITY));
  tv=NULL;if(fluid){
   if(THREAD_SUB_THREADS(t)==NULL){fclose(fp);Error("batch_export: fluid is not a mixture.\n");return;}
   tv=THREAD_SUB_THREAD(t,1);
   if(tv==NULL){fclose(fp);Error("batch_export: missing vapor phase 1.\n");return;}
   if(!NNULLP(THREAD_STORAGE(tv,SV_VOF))||!NNULLP(THREAD_STORAGE(t,SV_P))){
    fclose(fp);Error("batch_export: missing vapor fraction or mixture pressure storage.\n");return;
   }
  }
  checked=1;batch_io_note("cell-owned-storage-ready",t);
  }
  C_CENTROID(x,c,t);
   fprintf(fp,"%.17g,%lld,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%.17g,%.17g",
    (double)CURRENT_TIME,(long long)N_TIME,batch_rank(),THREAD_ID(t),fluid,(double)x[0],(double)x[1],batch_z(x),
    (double)C_VOLUME(c,t),(double)C_T(c,t),have_r?(double)C_R(c,t):0.0,have_r,fluid?(double)C_VOF(c,tv):0.0,fluid?(double)C_P(c,t):0.0);
   for(j=0;j<BATCH_UDM_COUNT;j++)fprintf(fp,",%.17g",(double)C_UDMI(c,t,j));fputc('\n',fp);
  }end_c_loop_int(c,t)
 }
 if(ferror(fp)){fclose(fp);Error("batch_export: writing cell UDM table failed.\n");return;}
 if(fclose(fp)!=0)Error("batch_export: closing cell UDM table failed.\n");
}
static void batch_faces(Domain *d)
{
 FILE *fp;char name[220];Thread *t,*shadow,*ft,*st;face_t f;int i,j,checked;real x[ND_ND],a[ND_ND];
 snprintf(name,sizeof(name),"%sdiagnostics/udm_faces_s%lld_part%d.csv",batch_output_prefix,(long long)N_TIME,batch_rank());
 fp=fopen(name,"w");if(!fp){Error("batch_export: cannot open face diagnostics in case working directory.\n");return;}
 batch_header(fp,"time_s,step,rank,fluid_wall_id,solid_shadow_id,fluid_cell_zone_id,solid_cell_zone_id,x_m,y_m,z_m,raw_native_area");
 for(i=0;i<BATCH_PAIR_COUNT;i++){
  t=Lookup_Thread(d,batch_wall_ids[i]);if(t==NULL)continue;
  batch_io_note("face-zone",t);
  if(THREAD_N_ELEMENTS_INT(t)==0)continue;
  ft=THREAD_T0(t);
  if(!ft){fclose(fp);Error("batch_export: physical wall has no adjacent cell thread.\n");return;}
  checked=0;
  begin_f_loop(f,t){if(!batch_owned(F_C0(f,t),ft))continue;
  if(!checked){
  batch_io_note("face-owned-storage-check",t);
  shadow=THREAD_SHADOW(t);ft=THREAD_T0(t);st=shadow?THREAD_T0(shadow):NULL;
  if(!batch_storage(t)||!ft||!st||THREAD_ID(shadow)!=batch_shadow_ids[i]||!batch_fluid(ft)||!batch_solid(st)){
   fclose(fp);Error("batch_export: missing UDM or incorrect fluid-wall/solid-shadow adjacency.\n");return;
  }
  checked=1;batch_io_note("face-owned-storage-ready",t);
  }
  F_CENTROID(x,f,t);F_AREA(a,f,t);
   fprintf(fp,"%.17g,%lld,%d,%d,%d,%d,%d,%.17g,%.17g,%.17g,%.17g",(double)CURRENT_TIME,(long long)N_TIME,
    batch_rank(),THREAD_ID(t),THREAD_ID(shadow),THREAD_ID(ft),THREAD_ID(st),(double)x[0],(double)x[1],batch_z(x),(double)NV_MAG(a));
   for(j=0;j<BATCH_UDM_COUNT;j++)fprintf(fp,",%.17g",(double)F_UDMI(f,t,j));fputc('\n',fp);
  }end_f_loop(f,t)
 }
 if(ferror(fp)){fclose(fp);Error("batch_export: writing face UDM table failed.\n");return;}
 if(fclose(fp)!=0)Error("batch_export: closing face UDM table failed.\n");
}
static void batch_reset(Domain *d)
{
 Thread *t;cell_t c;face_t f;int j,checked;
 /* Caller MUST subsequently execute the selected model's NEW start.
  * Do not call after model preparation, during a step, or on a resume. */
 thread_loop_c(t,d){if(!batch_fluid(t)&&!batch_solid(t))continue;
  if(THREAD_N_ELEMENTS_INT(t)==0)continue;
  checked=0;
  begin_c_loop_int(c,t){if(!batch_owned(c,t))continue;
   if(!checked){if(!batch_storage(t)){Error("batch_reset_history: missing global 64 cell UDM.\n");return;}checked=1;}
   for(j=20;j<BATCH_UDM_COUNT;j++)C_UDMI(c,t,j)=0.0;
  }end_c_loop_int(c,t)
 }
 thread_loop_f(t,d){
  if(!BOUNDARY_FACE_THREAD_P(t)||THREAD_N_ELEMENTS_INT(t)==0||THREAD_T0(t)==NULL)continue;
  checked=0;
  /* Both fluid and solid shadows are cleared in the NEW branch. */
  begin_f_loop(f,t){if(!batch_owned(F_C0(f,t),THREAD_T0(t)))continue;
   if(!checked){if(!batch_storage(t)){Error("batch_reset_history: missing global 64 face UDM.\n");return;}checked=1;}
   for(j=20;j<BATCH_UDM_COUNT;j++)F_UDMI(f,t,j)=0.0;
  }end_f_loop(f,t)
 }
}
static void batch_step_metrics(Domain *d)
{
 Thread *t,*tl,*tv,*ft;cell_t c;face_t f;FILE *fp,*check;char filename[220];
 int j,i,fluid,have_r,have_h,checked,newfile=0,fluid_h_ok=1,solid_h_ok=1,solid_mass_ok=1;
 long long nf=0,ns=0,nwall=0,bad=0,udm_bad=0;
 double V,T,p,alpha,rl,rv,rho,H,A,tw,delta,rhol,q,a[ND_ND];
 double vap=0,vmass=0,fmass=0,smass=0,macro=0,film=0,total=0,fluidH=0,solidH=0;
 double fTlo=DBL_MAX,fThi=-DBL_MAX,sTlo=DBL_MAX,sThi=-DBL_MAX,plo=DBL_MAX,phi=-DBL_MAX;
 double wallA=0,twA=0,twlo=DBL_MAX,twhi=-DBL_MAX,deltaA=0,dlo=DBL_MAX,dhi=-DBL_MAX,inventory=0,filmQ=0;
 if(!d||!Data_Valid_P()||N_UDM<BATCH_UDM_COUNT){Error("batch_metrics: complete data with 64 global UDM required.\n");return;}
 thread_loop_c(t,d){
  fluid=batch_fluid(t);if(!fluid&&!batch_solid(t))continue;
  if(THREAD_N_ELEMENTS_INT(t)==0)continue;
  checked=0;have_r=have_h=0;tl=tv=NULL;
  begin_c_loop_int(c,t){
   if(!batch_owned(c,t))continue;
   if(!checked){
   if(!batch_storage(t)||!NNULLP(THREAD_STORAGE(t,SV_T))){bad++;break;}
  have_r=NNULLP(THREAD_STORAGE(t,SV_DENSITY));have_h=NNULLP(THREAD_STORAGE(t,SV_H));
  tl=tv=NULL;
  if(fluid&&THREAD_SUB_THREADS(t)!=NULL){tl=THREAD_SUB_THREAD(t,0);tv=THREAD_SUB_THREAD(t,1);}
   checked=1;
   }
   for(j=0;j<BATCH_UDM_COUNT;j++)if(!batch_good((double)C_UDMI(c,t,j))){bad++;udm_bad++;}
   V=(double)C_VOLUME(c,t)*BATCH_METRIC_FACTOR;T=(double)C_T(c,t);
   if(!batch_good(V)||V<=0||!batch_good(T)){bad++;continue;}
   if(fluid){
    nf++;if(T<fTlo)fTlo=T;if(T>fThi)fThi=T;
    if(!tl||!tv||!NNULLP(THREAD_STORAGE(tl,SV_DENSITY))||!NNULLP(THREAD_STORAGE(tv,SV_DENSITY))||!NNULLP(THREAD_STORAGE(tv,SV_VOF))||!NNULLP(THREAD_STORAGE(t,SV_P))){bad++;continue;}
    alpha=(double)C_VOF(c,tv);rl=(double)C_R(c,tl);rv=(double)C_R(c,tv);p=(double)C_P(c,t);
    if(!batch_good(alpha)||alpha<0||alpha>1||!batch_good(rl)||rl<=0||!batch_good(rv)||rv<=0||!batch_good(p)){bad++;continue;}
    vap+=alpha*V;vmass+=alpha*rv*V;fmass+=(alpha*rv+(1-alpha)*rl)*V;
    macro+=(double)C_UDMI(c,t,BATCH_PC_MACRO)*V;
    film+=(double)C_UDMI(c,t,BATCH_PC_FILM)*V;
    total+=(double)C_UDMI(c,t,BATCH_PC_TOTAL)*V;
    if(p<plo)plo=p;if(p>phi)phi=p;
    if(have_r&&have_h){rho=(double)C_R(c,t);H=(double)C_H(c,t);if(batch_good(rho)&&rho>0&&batch_good(H))fluidH+=rho*H*V;else fluid_h_ok=0;}
    else fluid_h_ok=0;
   }else{
    ns++;if(T<sTlo)sTlo=T;if(T>sThi)sThi=T;
    if(have_r){rho=(double)C_R(c,t);if(batch_good(rho)&&rho>0)smass+=rho*V;else{solid_mass_ok=0;solid_h_ok=0;rho=0;}}
    else{solid_mass_ok=0;solid_h_ok=0;rho=0;}
    if(have_h&&rho>0){H=(double)C_H(c,t);if(batch_good(H))solidH+=rho*H*V;else solid_h_ok=0;}
    else solid_h_ok=0;
   }
  }end_c_loop_int(c,t)
 }
 for(i=0;i<BATCH_PAIR_COUNT;i++){
  t=Lookup_Thread(d,batch_wall_ids[i]);if(t==NULL)continue;
  if(THREAD_N_ELEMENTS_INT(t)==0)continue;
  ft=THREAD_T0(t);if(!ft){bad++;continue;}checked=0;
  begin_f_loop(f,t){
   if(!batch_owned(F_C0(f,t),ft))continue;
   if(!checked){if(!batch_storage(t)||!batch_fluid(ft)){bad++;break;}checked=1;}
   nwall++;for(j=0;j<BATCH_UDM_COUNT;j++)if(!batch_good((double)F_UDMI(f,t,j))){bad++;udm_bad++;}
   F_AREA(a,f,t);A=(double)NV_MAG(a)*BATCH_METRIC_FACTOR;
   tw=(double)F_UDMI(f,t,BATCH_PF_TW);delta=(double)F_UDMI(f,t,BATCH_PF_DELTA);
   rhol=(double)F_UDMI(f,t,BATCH_PF_RHOL);q=(double)F_UDMI(f,t,BATCH_PF_QFILM);
   /* Diagnostics MUST follow the accepted model commit, never a trial state. */
   if(!batch_good((double)F_UDMI(f,t,BATCH_PF_TIME))||fabs((double)F_UDMI(f,t,BATCH_PF_TIME)-(double)CURRENT_TIME)>1e-12)bad++;
   if(!batch_good(A)||A<=0||!batch_good(tw)||tw<=0||!batch_good(delta)||delta<0||!batch_good(rhol)||rhol<=0||!batch_good(q)){bad++;continue;}
   wallA+=A;twA+=tw*A;deltaA+=delta*A;inventory+=rhol*delta*A;filmQ+=q*A;
   if(tw<twlo)twlo=tw;if(tw>twhi)twhi=tw;if(delta<dlo)dlo=delta;if(delta>dhi)dhi=delta;
  }end_f_loop(f,t)
 }
 if(nf==0){fTlo=fThi=plo=phi=0;}if(ns==0)sTlo=sThi=0;
 if(wallA<=0){twlo=twhi=dlo=dhi=0;}
 if(!fluid_h_ok)fluidH=0;if(!solid_h_ok)solidH=0;if(!solid_mass_ok)smass=0;
 snprintf(filename,sizeof(filename),"%sreports/step_metrics_part%d.csv",batch_output_prefix,batch_rank());
 check=fopen(filename,"r");if(check)fclose(check);else newfile=1;
 fp=fopen(filename,"a");if(!fp){Error("batch_metrics: cannot append rank metrics in reports/.\n");return;}
 if(newfile)fputs("time_s,step,dt_s,rank,node_pid,owned_fluid_cells,owned_solid_cells,owned_physical_walls,vapor_measure,vapor_mass,fluid_mass,solid_mass,macro_mass_rate,film_mass_rate,total_mass_rate,fluid_T_min_K,fluid_T_max_K,solid_T_min_K,solid_T_max_K,pressure_gauge_min_Pa,pressure_gauge_max_Pa,model_wall_area,model_wall_T_mean_K,model_wall_T_min_K,model_wall_T_max_K,film_thickness_mean_m,film_thickness_min_m,film_thickness_max_m,film_inventory_mass,film_heat_power,raw_native_fluid_enthalpy_inventory,raw_native_solid_enthalpy_inventory,raw_native_fluid_enthalpy_available,raw_native_solid_enthalpy_available,solid_mass_available,nonfinite_count,invalid_sample_count\n",fp);
 fprintf(fp,"%.17g,%lld,%.17g,%d,%d,%lld,%lld,%lld",(double)CURRENT_TIME,(long long)N_TIME,(double)CURRENT_TIMESTEP,batch_rank(),batch_pid(),nf,ns,nwall);
 fprintf(fp,",%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g",vap,vmass,fmass,smass,macro,film,total);
 fprintf(fp,",%.17g,%.17g,%.17g,%.17g,%.17g,%.17g",fTlo,fThi,sTlo,sThi,plo,phi);
 fprintf(fp,",%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g",wallA,wallA>0?twA/wallA:0,twlo,twhi,wallA>0?deltaA/wallA:0,dlo,dhi);
 fprintf(fp,",%.17g,%.17g,%.17g,%.17g,%d,%d,%d,%lld,%lld\n",inventory,filmQ,fluidH,solidH,fluid_h_ok,solid_h_ok,solid_mass_ok,udm_bad,bad);
 if(fflush(fp)!=0||ferror(fp)){fclose(fp);Error("batch_metrics: writing accepted-step metrics failed.\n");return;}
 if(fclose(fp)!=0){Error("batch_metrics: closing accepted-step metrics failed.\n");return;}
 if(bad>0)Error("batch_metrics: nonfinite/invalid UDM, fields or uncommitted face history detected; step CSV flushed.\n");
}
#endif
DEFINE_ON_DEMAND(batch_qualification_outputs)
{
#if !RP_HOST
 batch_output_prefix="results/qualification/";
 Message("[BATCH] Qualification-only I/O route rank=%d prefix=%s; model/history unchanged.\n",batch_rank(),batch_output_prefix);
#endif
}
DEFINE_ON_DEMAND(batch_reset_history)
{
#if !RP_HOST
 Domain *d=Get_Domain(1);
 if(!d||!Data_Valid_P()||N_UDM<BATCH_UDM_COUNT){Error("batch_reset_history: read complete initialized data with 64 global UDM first.\n");return;}
 batch_reset(d);
 Message("[BATCH] NEW BRANCH reset rank=%d t=%.17g step=%lld UDM20..63 only; T/H/VOF unchanged. Run model start next.\n",batch_rank(),(double)CURRENT_TIME,(long long)N_TIME);
#endif
}
DEFINE_ON_DEMAND(batch_export)
{
#if !RP_HOST
 Domain *d=Get_Domain(1);
 if(!d||!Data_Valid_P()||N_UDM<BATCH_UDM_COUNT){Error("batch_export: complete initialized data and 64 global UDM required.\n");return;}
 batch_io_note("begin-export",NULL);
 batch_cells(d);batch_io_note("cells-complete",NULL);
 batch_faces(d);batch_io_note("faces-complete",NULL);
 Message("[BATCH] UDM snapshot rank=%d t=%.17g step=%lld (owner cell + physical fluid wall, 64 UDM).\n",batch_rank(),(double)CURRENT_TIME,(long long)N_TIME);
#endif
}
DEFINE_ON_DEMAND(batch_export_faces)
{
#if !RP_HOST
 Domain *d=Get_Domain(1);
 if(!d||!Data_Valid_P()||N_UDM<BATCH_UDM_COUNT){Error("batch_export_faces: complete initialized data and 64 global UDM required.\n");return;}
 batch_faces(d);
#endif
}
DEFINE_EXECUTE_AT_END(batch_metrics)
{
#if !RP_HOST
 batch_step_metrics(Get_Domain(1));
#endif
}
