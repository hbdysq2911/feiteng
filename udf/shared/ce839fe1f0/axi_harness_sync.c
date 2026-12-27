/* Native test I/O helper only. No model, VOF, temperature or owner history edit.
 * Snapshot each physical-owner wall face, exchange standard face UDM storage,
 * and fail collectively if any of the 72 owner values changed.
 */
#include "udf.h"
#include "sg.h"
#include "sg_mphase.h"
#include "para.h"
#include <stdlib.h>
#include <string.h>

DEFINE_ON_DEMAND(axis_harness_sync)
{
#if !RP_HOST
#if RP_NODE
 typedef struct {face_t f;Thread *t;real value[72];} Saved;
 Domain *d=Get_Domain(1);Thread *t;face_t f;Saved *saved=NULL;
 int count=0,i=0,k,bad=0,changed=0,total_count,total_changed;
 if(!MULTIPLE_COMPUTE_NODE_P)return;
 thread_loop_f(t,d){
  if(THREAD_ID(t)!=37&&THREAD_ID(t)!=40)continue;
  begin_f_loop(f,t){if(C_PART(F_C0(f,t),THREAD_T0(t))==myid)count++;}end_f_loop(f,t)
 }
 saved=(Saved *)calloc((size_t)(count?count:1),sizeof(Saved));
 if(!saved)bad=1;
 if(PRF_GISUM1(bad)){free(saved);Error("AXIS_HARNESS_SYNC: collective allocation failure.\n");return;}
 thread_loop_f(t,d){
  if(THREAD_ID(t)!=37&&THREAD_ID(t)!=40)continue;
  begin_f_loop(f,t){
   if(C_PART(F_C0(f,t),THREAD_T0(t))!=myid)continue;
   saved[i].f=f;saved[i].t=t;
   for(k=0;k<72;k++)saved[i].value[k]=F_UDMI(f,t,k);
   i++;
  }end_f_loop(f,t)
 }
 EXCHANGE_SVAR_ALL_FACE_MESSAGE(d,(SV_UDM_I,SV_NULL));
 for(i=0;i<count;i++)for(k=0;k<72;k++){
  real now=F_UDMI(saved[i].f,saved[i].t,k);
  if(memcmp(&now,&saved[i].value[k],sizeof(real))!=0){changed++;break;}
 }
 free(saved);
 total_changed=PRF_GISUM1(changed);total_count=PRF_GISUM1(count);
 Message0("[AXIS-HARNESS-SYNC] owner_faces=%d changed_owner_faces=%d\n",total_count,total_changed);
 if(total_count<=0||total_changed){Error("AXIS_HARNESS_SYNC: unexpected owner coverage or changed owner UDM.\n");return;}
#endif
#endif
}
