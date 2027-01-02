"""Deterministic AMR1 -> AMR2 computation pass, before transport changes."""
from pathlib import Path

def transform(c):
    def sub(a,b,n=1):
        nonlocal c
        if c.count(a)!=n:raise ValueError((a,c.count(a),n))
        c=c.replace(a,b)
    # Every wall group is already ordered by x after global face packet sorting.
    # Dispatch all walls (not merely the current zone) for the corner test.
    sub("static int pm_collect_full(Domain *d,int build)", """/* AMR2. Each wall is a sorted run produced by pm_facetcmp. Use the
 * same squared test as the final predicate, including endpoints. Never
 * subtract tolerance to form a potentially rounded coordinate bound. */
static int cv_face_lo(int start,int end,double x,double limit2)
{
 while(start<end){
  int mid=start+(end-start)/2;double dx=x-pm_faces[mid].x;
  if(dx>0.0&&dx*dx>limit2)start=mid+1;else end=mid;
 }
 return start;
}
static int cv_starts[PM_WALL_COUNT+1];
static int cv_face_runs(void)
{
 int i,n=0;
 for(i=0;i<pm_nf;i++){
  if(!i||pm_faces[i-1].wall!=pm_faces[i].wall){
   if(n>=PM_WALL_COUNT)return 0;
   cv_starts[n++]=i;
  }else if(pm_faces[i-1].x>pm_faces[i].x)return 0;
 }
 cv_starts[n]=pm_nf;
 return n==PM_WALL_COUNT;
}
static int pm_collect_full(Domain *d,int build)""")
    sub("""  for(i=0;i<pm_nlf;i++){
   PMLocalFace *l=&pm_lf[i];F_CENTROID(x,l->f,l->t);match=0;l->gi=-1;
   for(j=0;j<pm_nf;j++){
    PMFace *w=&pm_faces[j];dx=x[0]-w->x;dy=x[1]-w->y;dz=PM_Z(x)-w->z;
    if(THREAD_ID(l->t)==(l->solid?w->shadow:w->wall)&&dx*dx+dy*dy+dz*dz<=PM_GEOM_TOL*PM_GEOM_TOL){l->gi=j;match++;}
   }if(match!=1)pm_die("Local selected face key is ambiguous.");
  }""", """  if(!cv_face_runs()){pm_die("Unexpected wall order in sorted global graph.");goto done;}
  for(i=0;i<pm_nlf;i++){
   int run;PMLocalFace *l=&pm_lf[i];F_CENTROID(x,l->f,l->t);match=0;l->gi=-1;
   for(run=0;run<PM_WALL_COUNT;run++){
    int start=cv_starts[run],end=cv_starts[run+1];PMFace *first=&pm_faces[start];
    if(THREAD_ID(l->t)!=(l->solid?first->shadow:first->wall))continue;
    for(j=cv_face_lo(start,end,x[0],PM_GEOM_TOL*PM_GEOM_TOL);j<end;j++){
     PMFace *w=&pm_faces[j];dx=x[0]-w->x;
     if(dx<0.0&&dx*dx>PM_GEOM_TOL*PM_GEOM_TOL)break;
     dy=x[1]-w->y;dz=PM_Z(x)-w->z;
     if(THREAD_ID(l->t)==(l->solid?w->shadow:w->wall)&&dx*dx+dy*dy+dz*dz<=PM_GEOM_TOL*PM_GEOM_TOL){l->gi=j;match++;}
    }
   }
   if(match!=1)pm_die("Local selected face key is ambiguous.");
  }""")
    sub("""  for(j=0;j<pm_nf;j++){
   PMFace *v=&pm_faces[j];double dx=v->x-p->x,dy=v->y-p->y,dz=v->z-p->z;
   if(dx*dx+dy*dy+dz*dz<limit*limit&&p->nx*v->nx+p->ny*v->ny+p->nz*v->nz<PM_WALL_NORMAL_COS_MIN){p->smooth=0;break;}
  }""", """  for(k=0;k<PM_WALL_COUNT&&p->smooth;k++){
   int end=cv_starts[k+1];
   for(j=cv_face_lo(cv_starts[k],end,p->x,limit*limit);j<end;j++){
    PMFace *v=&pm_faces[j];double dx=v->x-p->x,dy=v->y-p->y,dz=v->z-p->z;
    if(dx>0.0&&dx*dx>limit*limit)break;
    if(dx*dx+dy*dy+dz*dz<limit*limit&&p->nx*v->nx+p->ny*v->ny+p->nz*v->nz<PM_WALL_NORMAL_COS_MIN){p->smooth=0;break;}
   }
  }""")
    # One owner plus every cell in the thermal reduction. Other terms are
    # exactly zero by construction and every non-heat owner checks its dT.
    sub("static int *pm_heat_cells=NULL,pm_heat_count=0;", """static int *pm_heat_cells=NULL,pm_heat_count=0;
/* AMR2. Ordered union of all owners local to this rank and all wall cells.
 * Reference heat and the complete ordered nonzero heat sum are replicated.
 * Non-wall heat coefficients are calloc zero and never assigned. Their
 * finite temperature check, diagnostic UDMs and callbacks use the owner.
 * All wall film sources stay replicated for ghost inspection and tracing. */
static int *cv_output=NULL,cv_nout=0,cv_nfluid=0;""")
    sub(" free(pm_heat_cells);", " free(cv_output);cv_output=NULL;cv_nout=cv_nfluid=0;\n free(pm_heat_cells);")
    sub("  pm_heat_cells=(int*)calloc", """  cv_output=(int*)malloc((size_t)gc*sizeof(*cv_output));
  if(!cv_output)pm_die("AMR2 diagnostic index allocation failed.");
  pm_heat_cells=(int*)calloc""")
    sub("   if(p->heat_required)pm_heat_cells[pm_heat_count++]=i;", """   if(p->heat_required)pm_heat_cells[pm_heat_count++]=i;
   if(p->heat_required||p->owner==pm_rank()){
    cv_output[cv_nout++]=i;
    if(p->fluid)cv_nfluid++;
   }""")
    sub(" for(i=0;i<pm_nt;i++){\n  PMCell *p=&pm_cells[i];double change=p->T-p->energy_Tref;",
        " for(i=0;i<cv_nout;i++){\n  PMCell *p=&pm_cells[cv_output[i]];double change=p->T-p->energy_Tref;")
    sub("for(i=0;i<pm_nt;i++)pm_cells[i].heat_seen=pm_cells[i].transfer_seen=0;",
        "for(i=0;i<pm_nlc;i++)pm_cells[pm_lc[i].gi].heat_seen=pm_cells[pm_lc[i].gi].transfer_seen=0;",2)
    sub(" for(i=0;i<pm_nt;i++){\n  PMCell *p=&pm_cells[i];\n  p->energy_Tref=p->T;",
        " for(i=0;i<cv_nout;i++){\n  PMCell *p=&pm_cells[cv_output[i]];\n  p->energy_Tref=p->T;")
    sub("for(i=0;i<pm_nt;i++)pm_cells[i].energy_Tref=pm_cells[i].T;",
        "for(i=0;i<cv_nout;i++){PMCell *p=&pm_cells[cv_output[i]];p->energy_Tref=p->T;}")
    sub(" for(i=0;i<pm_nc;i++){\n  PMCell *p=&pm_cells[i];\n  p->udm[PC_STARTUP_FACTOR]",
        " for(i=0;i<cv_nfluid;i++){\n  PMCell *p=&pm_cells[cv_output[i]];\n  p->udm[PC_STARTUP_FACTOR]")
    sub(" for(i=0;i<pm_nc;i++){\n  PMCell *p=&pm_cells[i];\n  pm_store_geometry_diagnostics(p);",
        " for(i=0;i<cv_nfluid;i++){\n  PMCell *p=&pm_cells[cv_output[i]];\n  pm_store_geometry_diagnostics(p);")
    sub(" for(i=0;i<pm_nc;i++)pm_store_geometry_diagnostics(&pm_cells[i]);",
        " for(i=0;i<cv_nfluid;i++)pm_store_geometry_diagnostics(&pm_cells[cv_output[i]]);")
    sub("""#if PM_DIAGNOSTIC_T_GRAD || PM_MODEL_KIND == 2
  if(diagnostics){pm_gradient(i,1,g);p->tx=g[0];p->ty=g[1];p->tz=g[2];}
#else
  p->tx=p->ty=p->tz=0.0;
#endif
  if(alpha_hit)continue;""","")
    sub(" if(alpha_hit&&!diagnostics){pm_alpha_geometry_valid=1;return;}", """ /* Owner diagnostics only. T never enters the alpha gradient or BFS.
  * All neighbour temperatures are still synchronized by owner exchange. */
#if PM_DIAGNOSTIC_T_GRAD || PM_MODEL_KIND == 2
 if(diagnostics)for(n=0;n<cv_nfluid;n++){
  PMCell *p=&pm_cells[cv_output[n]];
  pm_gradient(cv_output[n],1,g);p->tx=g[0];p->ty=g[1];p->tz=g[2];
 }
#endif
#if PM_CACHE_ALPHA_GEOMETRY
 if(alpha_hit){pm_alpha_geometry_valid=1;return;}
#endif""")
    sub("""#if PM_CACHE_ALPHA_GEOMETRY
 if(alpha_hit){pm_alpha_geometry_valid=1;return;}
#endif
 /* Union BFS:""", " /* Union BFS:")
    # Fluent rpget must not be invoked in every face iteration.
    sub(" int i,born=0,rewet=0,dried=0;", " int i,born=0,rewet=0,dried=0;PMCounter step;")
    sub(" when=(double)CURRENT_TIME;\n dt=pm_cache_dt;", " when=(double)CURRENT_TIME;step=N_TIME;\n dt=pm_cache_dt;")
    sub("  w->hist[PF_TIME]=CURRENT_TIME;\n  if(delta", "  w->hist[PF_TIME]=when;\n  if(delta")
    sub("  w->hist[PF_STATS_TIME]=CURRENT_TIME;\n  w->hist[PF_ACCEPTED_STEP]=(double)N_TIME;",
        "  w->hist[PF_STATS_TIME]=when;\n  w->hist[PF_ACCEPTED_STEP]=(double)step;")
    return c

def apply(src):
    path=Path(src)/'model.c'
    text=transform(path.read_text(encoding='ascii'))
    path.write_text(text,encoding='ascii',newline='\n')
