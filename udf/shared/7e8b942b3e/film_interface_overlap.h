#ifndef PM_FILM_INTERFACE_OVERLAP_H
#define PM_FILM_INTERFACE_OVERLAP_H

/* Each affine piece gives the fraction of the physical step for which the
 * reconstructed interface is inside one modeled film's geometric envelope. */
typedef struct {
 double start,end,offset,slope;
} PMIHFilmPiece;

static int pm_ih_film_clip(double offset,double slope,double low,double high,
                           double *start,double *end)
{
 double a,b;
 if(slope==0.0)return offset>=low&&offset<=high;
 a=(low-offset)/slope;
 b=(high-offset)/slope;
 *start=fmax(*start,fmin(a,b));
 *end=fmin(*end,fmax(a,b));
 return *end>*start;
}

static int pm_ih_film_pieces(const PMCell *cell,const PMFace *wall,
                             PMIHSegment segment,PMIHPoint normal,double dt,
                             PMIHFilmPiece *parts)
{
 double nx,ny,tx,ty,dx,dy,ax,ay,z0,dz,t0,d_t,lo,hi,start,end,wet,drop;
 int count=0;
 if(!wall->thermal||wall->film_duration<=0.0||wall->base<=PM_DRY_DELTA)
  return 0;

 nx=wall->nx;
 ny=wall->ny;
 /* Orient the wall normal from solid to liquid. The supplied interface
  * normal points from liquid to vapor. Require the liquid side at the wall. */
 if((cell->x-wall->wall_mid_x)*nx+(cell->y-wall->wall_mid_r)*ny<0.0){
  nx=-nx;
  ny=-ny;
 }
 if(normal.x*nx+normal.r*ny<=0.0)return 0;
 tx=-ny;
 ty=nx;
 dx=segment.b.x-segment.a.x;
 dy=segment.b.r-segment.a.r;
 ax=segment.a.x-wall->wall_mid_x;
 ay=segment.a.r-wall->wall_mid_r;
 z0=ax*nx+ay*ny;
 dz=dx*nx+dy*ny;
 t0=ax*tx+ay*ty;
 d_t=dx*tx+dy*ty;
 lo=0.0;
 hi=1.0;
 if(!pm_ih_film_clip(t0,d_t,-wall->wall_half_length,wall->wall_half_length,&lo,&hi))
  return 0;
 wet=fmin(wall->film_duration/dt,1.0);
 drop=fmax(0.0,wall->base-wall->trial);
 start=lo;
 end=hi;
 if(pm_ih_film_clip(z0,dz,0.0,wall->base-drop,&start,&end)){
  parts[count++]=(PMIHFilmPiece){start,end,wet,0.0};
 }
 /* Approximate thickness evolution by the secant between the two frozen
  * endpoint thicknesses during the wet portion of the accepted interval. */
 if(drop<=DBL_EPSILON*wall->base||(dz==0.0&&z0<=wall->base-drop))return count;
 start=lo;
 end=hi;
 if(pm_ih_film_clip(z0,dz,wall->base-drop,wall->base,&start,&end)){
  parts[count++]=(PMIHFilmPiece){start,end,wet*(wall->base-z0)/drop,-wet*dz/drop};
 }
 return count;
}

static double pm_ih_film_weight(const PMIHFilmPiece *piece,double s)
{
 return fmin(1.0,fmax(0.0,piece->offset+piece->slope*s));
}

static double pm_ih_film_integral(const PMIHFilmPiece *parts,int count,PMIHSegment segment)
{
 double left=0.0,blocked=0.0;
 double r0=segment.a.r;
 double dr=segment.b.r-r0;
 while(left<1.0){
  int i,j,best=-1;
  double right=1.0,mid,weight=0.0;
  for(i=0;i<count;i++){
   const PMIHFilmPiece *a=&parts[i];
   if(a->start>left)right=fmin(right,a->start);
   if(a->end>left)right=fmin(right,a->end);
   /* At a corner the same interface may reach two film envelopes.
    * Both evaporation histories start at the same time. Integrate the
    * maximum overlap in time instead of counting both overlaid surfaces. */
   for(j=0;j<i;j++){
    const PMIHFilmPiece *b=&parts[j];
    double slope=a->slope-b->slope;
    if(slope!=0.0){
     double crossing=(b->offset-a->offset)/slope;
     if(crossing>left&&crossing<right&&crossing>a->start&&crossing<a->end&&
        crossing>b->start&&crossing<b->end)right=crossing;
    }
   }
  }
  mid=left+0.5*(right-left);
  for(i=0;i<count;i++){
   const PMIHFilmPiece *a=&parts[i];
   if(a->start<=left&&right<=a->end&&pm_ih_film_weight(a,mid)>weight){
    weight=pm_ih_film_weight(a,mid);
    best=i;
   }
  }
  if(best>=0){
   const PMIHFilmPiece *a=&parts[best];
   /* r(s) and the overlap time fraction are affine on this piece.
    * Simpson's rule integrates their quadratic product exactly. */
   blocked+=(right-left)/6.0*((r0+dr*left)*pm_ih_film_weight(a,left)+
               4.0*(r0+dr*mid)*weight+(r0+dr*right)*pm_ih_film_weight(a,right));
  }
  left=right;
 }
 return blocked;
}

static double pm_ih_available_area(const PMCell *owner,const PMCell *other,
                                    PMIHSegment segment,PMIHPoint normal,double dt)
{
 const PMCell *sides[2]={owner,other};
 PMIHFilmPiece stack[8],*parts=stack;
 double area=pm_ih_area(segment),blocked;
 int i,face,count=0,active=0;
 if(area<=0.0||dt<=0.0)return area;
 for(i=0;i<2;i++){
  const PMCell *cell=sides[i];
  if(!cell||cell->ml<=0.0)continue;
  for(face=cell->first;face>=0;face=pm_faces[face].next){
   if(pm_faces[face].thermal)active++;
  }
 }
 if(active==0)return area;
 if(active>4){
  parts=(PMIHFilmPiece*)malloc(2U*(size_t)active*sizeof(*parts));
  if(!parts){pm_die("Could not compute wall-film/VOF interface overlap.");return 0.0;}
 }
 /* An exact shared face can have valid nonoverlapping film footprints
  * owned by both neighbours. Union both sets before integration. */
 for(i=0;i<2;i++){
  const PMCell *cell=sides[i];
  if(!cell||cell->ml<=0.0)continue;
  for(face=cell->first;face>=0;face=pm_faces[face].next){
   count+=pm_ih_film_pieces(cell,&pm_faces[face],segment,normal,dt,parts+count);
  }
 }
 blocked=count?pm_ih_film_integral(parts,count,segment)*
               hypot(segment.b.x-segment.a.x,segment.b.r-segment.a.r):0.0;
 if(parts!=stack)free(parts);
 if(!pm_finite(blocked)){pm_die("Nonfinite wall-film/VOF interface overlap.");return 0.0;}
 return fmax(0.0,area-blocked);
}

#endif
