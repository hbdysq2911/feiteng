/* Source-only film. Wall thickness is created at an accepted sweep.
 * Plan thermal depletion and vapor sources for the next physical interval. */
#ifndef LL_FILM_RESERVOIR_H
#define LL_FILM_RESERVOIR_H

static long long ml_plan_step=-1;
static double ml_plan_time=-1.0,ml_plan_dt=0.0;

static int ml_plan_matches(long long step,double end_time,double dt)
{
 return step==ml_plan_step && pm_clock_equal(end_time,ml_plan_time,dt) &&
        pm_dt_equal(dt,ml_plan_dt);
}

/* Only rebuild a plan that belongs to the current accepted boundary.
 * A missing or stale epoch still requires a valid restart. */
static int ml_plan_needs_retime(double dt)
{
 return !pm_dt_equal(dt,ml_plan_dt) &&
        pm_next_interval(ml_plan_time,(PMCounter)ml_plan_step,ml_plan_dt);
}

static double ml_wall_temperature(const PMFace *w,const PMCell *p)
{
 const PMCell *solid=&pm_cells[w->si];
 double kf=(1.0-p->av)*p->kl+p->av*p->kv;
 if(w->hist[PF_TW]>0.0)return w->hist[PF_TW];
 /* Startup before an accepted wall temperature has been saved. */
 return solid->T-(solid->T-p->T)*(w->ds/solid->kl)/
                 (w->ds/solid->kl+w->df/kf);
}

static void ml_plan_exchange(double end_time,long long step,double dt)
{
 int i;double ri,drive,q,expiry;
 ml_plan_step=-1;
 if(!pm_next_interval(end_time,(PMCounter)step,dt)){
  pm_die("Film evaporation requires the next accepted-clock interval and a positive time step.");return;
 }
 for(i=0;i<pm_nf;i++){
  PMCell *p=&pm_cells[pm_faces[i].ci];
  p->ml=p->mlraw=0.0;
  p->film_vap_seen=0;
  p->film_factor=1.0;
 }
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  w->base=w->hist[PF_DELTA];
  w->trial=w->base;
  w->thermal=0;
  w->qfilm=w->qraw=w->film_duration=0.0;
  if(!PM_FILM_ENABLED||w->base<=PM_DRY_DELTA)continue;
  drive=ml_wall_temperature(w,p)-p->Ts;
  if(!pm_finite(drive)){pm_die("Invalid film wall temperature.");return;}
  if(drive<=0.0)continue;
  ri=1.0/(PM_HFG*pm_tanasawa_coefficient(ML_REFERENCE_RHOV(p->Ts),PM_HFG,
           p->Ts,PM_RV,PM_ACCOMMODATION));
  if(!pm_finite(ri)||ri<0.0||
     !pm_film_step(w->base,PM_DRY_DELTA,dt,drive,p->kl,ri,p->rl,PM_HFG,
                   &w->trial,&q)){
   pm_die("Film depletion calculation failed.");return;
  }
  expiry=p->rl*PM_HFG*(w->base-PM_DRY_DELTA)/drive*
          ((w->base+PM_DRY_DELTA)/(2.0*p->kl)+ri);
  w->film_duration=pm_min(dt,expiry);
  w->thermal=1;
  w->qraw=q;
  p->mlraw+=q*w->A/(PM_HFG*p->V);
 }
 for(i=0;i<pm_nf;i++){
  PMFace *w=&pm_faces[i];PMCell *p=&pm_cells[w->ci];
  if(!w->thermal)continue;
  /* Trial thickness and interval-averaged heat share the same exact
   * depletion integral. No adjacent VOF or mass-Co source multiplier. */
  w->qfilm=w->qraw;
  p->ml=p->mlraw;
 }
 ml_plan_step=step;
 ml_plan_time=end_time;
 ml_plan_dt=dt;
}

static real ml_vapor_source(cell_t c,Thread *phase)
{
 Thread *mixture;PMCell *p;int i,at_start;
 long long step;
 double time,dt;
 if(!Data_Valid_P())return 0.0;
 if(!cv_assembly||cv_iter[2]!=N_ITER||!pm_cache_valid||pm_fault){
 step=(long long)N_TIME;time=(double)CURRENT_TIME;dt=(double)CURRENT_TIMESTEP;
 at_start=pm_accepted_view(time,(PMCounter)step,dt)&&step<PM_MAX_EXACT_SAVED_STEP;
 if(!pm_ready||(!ml_plan_matches(step,time,dt)&&
                !(at_start&&ml_plan_matches(step+1,time+dt,dt)))){
  pm_die("Stale film vapor source: set dt, then use matching start/resume.");return 0.0;
 }
 if(cv_assembly)cv_iter[2]=N_ITER;
 }
 mixture=THREAD_SUPER_THREAD(phase);
 if(!mixture||THREAD_SUB_THREAD(mixture,PM_VAPOR_INDEX)!=phase){
  pm_die("Hook the film vapor source on the vapor phase only.");return 0.0;
 }
 if(PARENT_CELL_THREAD_P(mixture))return 0.0;
 i=pm_index(c,mixture);
 if(i<0||i>=pm_nc){
  if(!pm_fault){
   real x[ND_ND];
   C_CENTROID(x,c,mixture);
   fprintf(stderr,"[PM-HN rank %d] vapor-source cell key zone=%d type=%d xyz=%.17g %.17g %.17g owner=%d\n",
    pm_rank(),THREAD_ID(mixture),THREAD_TYPE(mixture),(double)x[0],(double)x[1],(double)PM_Z(x),pm_owned(c,mixture));
   fflush(stderr);
  }
  pm_die("Unmapped film vapor source cell.");return 0.0;
 }
 p=&pm_cells[i];
 if(pm_owned(c,mixture))p->film_vap_seen=1;
 return (real)p->ml;
}
#endif
