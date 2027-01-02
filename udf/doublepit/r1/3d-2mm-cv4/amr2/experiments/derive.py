"""Recreate AMR2 from a verified, exported AMR1 UDF source folder. Writes a new folder."""
from pathlib import Path
import sys,shutil,hashlib,compute,comm
def replace(s,x,y,n=1):
 if s.count(x)!=n:raise ValueError((s.count(x),x))
 return s.replace(x,y)
def edges(s):
 # AMR1 only stores 4 zeroes in positions 8..11 (legacy 2D edge endpoints).
 # In 3D all keys, owners, neighbours and exact audit bytes 0..7 are retained.
 for x,y in [
 ('PM_EW=12','PM_EW=8'),
 ('{0,1,2,6,3,4,5,7,8,9,10,11}', '{0,1,2,6,3,4,5,7}'),
 ('     e[8]=e[9]=e[10]=e[11]=0.;','     /* AMR2 3D graph has no 2D edge endpoints. */'),
 ('static PMIHSegment *pm_ih_edges=NULL;',''),
 (' free(pm_ih_edges);pm_ih_edges=NULL;',''),
 ('  pm_ih_edges=(PMIHSegment*)calloc((size_t)(ge?ge:1),sizeof(PMIHSegment));',''),
 ('||!pm_saved_edges||!pm_ih_edges','||!pm_saved_edges'),
 ('    pm_ih_edges[k].a=(PMIHPoint){v[8],v[9]};\n    pm_ih_edges[k].b=(PMIHPoint){v[10],v[11]};','')]:
  s=replace(s,x,y)
 assert 'pm_ih_edges' not in s
 return s
def lossless(s):
 pairs=[
 ('static long long amr2_exchange_n[2]={0,0};', 'static long long amr2_exchange_n[2]={0,0},amr2_unchanged=0;'),
 (' int dirty=0,compact=0;real *sendbuf=pm_fast_local;', ' int dirty=0,compact=0,alpha_changed=0;real *sendbuf=pm_fast_local;'),
 ('    pm_fast_fluid_ok(p,v);','''    pm_fast_fluid_ok(p,v);
    /* Owner compares the current double with the last synchronized value.
     * Even sign-of-zero differences take the original full-alpha path. */
    if(!alpha_changed&&memcmp(v+1,&p->av,sizeof(double))!=0)alpha_changed=1;'''),
 (' if(!sparse)compact=pm_all_ok(!dirty);',''' /* Global integer minimum. 0 full, 1 T/a/P, 2 exact unchanged VOF.
  * Every physical owner is checked. Rebuild reseeds p->av for every rank. */
 if(!sparse)compact=pm_all_ok(dirty?0:(alpha_changed?1:2));
 if(compact==2)amr2_unchanged++;'''),
 ('if(fluid){sendbuf[dst++]=av;sendbuf[dst++]=pressure;}','if(fluid){if(compact==1)sendbuf[dst++]=av;sendbuf[dst++]=pressure;}'),
 ('count[r]=pm_fast_counts[r]+2*nf;', 'count[r]=pm_fast_counts[r]+(compact==2?1:2)*nf;'),
 ('''   if(p->fluid){p->av=pm_clip(v[1],0.0,1.0);p->p=v[2];}
   pos+=fluid?3:1;continue;'''.replace('pos+=fluid','pos+=p->fluid'),'''   if(p->fluid){
    if(compact==2)p->p=v[1];
    else{p->av=pm_clip(v[1],0.0,1.0);p->p=v[2];}
   }
   pos+=p->fluid?(compact==2?2:3):1;continue;'''),
 (' amr2_exchange_n[0]=amr2_exchange_n[1]=0;', ' amr2_unchanged=0;\n amr2_exchange_n[0]=amr2_exchange_n[1]=0;'),
 (' Message("[AMR2 COMM]', r''' Message("[AMR2 EXACT] alpha_unchanged=%lld\n",amr2_unchanged);
 Message("[AMR2 COMM]''')]
 for x,y in pairs:s=replace(s,x,y)
 return s
def guard(s):
 return replace(s," free(lc);free(le);free(lf);free(ac);free(ae);free(af);\n return !pm_fault;",''' free(lc);free(le);free(lf);free(ac);free(ae);free(af);
 /* Local owner/wall failures must not strand other ranks inside fast setup. */
 return pm_gate("global owner and wall map completion");''')

def derive(parent,target,mode='all',ns=150,stop=0.,protect=True):
 if ns not in (100,150,200,250,300) or mode not in ('compute','all'):raise ValueError('configuration')
 if hashlib.sha256((parent/'model.c').read_bytes()).hexdigest()!='30b7e5af3e563912691e612ece874a72c441f514f9bcfa43d022d2a52972cd1e':raise ValueError('AMR1 source required')
 shutil.copytree(parent,target)
 src=target;c=src/'model.c';h=src/'r1_config.h'
 compute.apply(src)
 s=edges(c.read_text('ascii'))
 # Retain identical timers in the before/after exchange builds.
 s=comm.transform(s)
 if mode=='compute':s=replace(s,'#define PM_AMR2_EXCHANGE 1','#define PM_AMR2_EXCHANGE 0')
 elif mode=='all':s=lossless(s)
 elif mode!='tree':raise ValueError(mode)
 s=replace(s,'[PM FINAL] PREPARE_ENTRY',f'[AMR2 {mode} {ns}ns] PREPARE_ENTRY')
 if stop>0:
  # Validation only. Choose the final sub-step without exceeding the solver's own decision.
  s=replace(s,'  next=(real)limit;',f'''  /* TRIAL ONLY: shorten final step for equal physical endpoints. */
  if({stop:.17g}>(double)CURRENT_TIME+1.e-13)limit=pm_min(limit,{stop:.17g}-(double)CURRENT_TIME);
  next=(real)limit;''')
 if protect:s=guard(s)
 c.write_text(s,'ascii',newline='\n')
 h.write_text(replace(h.read_text('ascii'),'#define R1_DT_MAX 1.5e-7',f'#define R1_DT_MAX {ns}e-9'),'ascii',newline='\n')

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('parent',type=Path);p.add_argument('target',type=Path)
 p.add_argument('--mode',choices=['compute','all'],default='all')
 p.add_argument('--ns',type=int,default=150)
 p.add_argument('--trial-end',type=float,default=0.,help='Absolute seconds. Use only in isolated timing trials.')
 p.add_argument('--before-guard',action='store_true',help='Reproduce the early timing build, not for production.')
 args=p.parse_args()
 derive(args.parent,args.target,args.mode,args.ns,args.trial_end,not args.before_guard)
