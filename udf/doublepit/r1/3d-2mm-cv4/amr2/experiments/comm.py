"""Patch CV4 AMR1 model.c communication only. No Fluent imports required."""
from pathlib import Path

BLOCK = r"""
/* AMR2 exact allgatherv. Rank-major offsets are the validated owner
 * permutation. No reductions on physical fields, no second global buffer.
 * The flag can also be set to 0 for a reference timing build. */
#ifndef PM_AMR2_EXCHANGE
#define PM_AMR2_EXCHANGE 1
#endif
static double amr2_exchange_s[2]={0.,0.},amr2_payload_mb[2]={0.,0.};
static long long amr2_exchange_n[2]={0,0};
#if RP_NODE && PM_AMR2_EXCHANGE
/* Rounds contain disjoint pairs. Lower rank sends first. Neither side
 * needs asynchronous progress or buffering. Endpoints of empty blocks
 * are identical on both partners, so both skip the same zero message. */
static void amr2_swap_block(real *buf,int me,int partner,int lo,int hi,
                            int other_lo,int other_hi,int tag)
{
 int ns=hi-lo,nr=other_hi-other_lo;
 if(me<partner){
  if(ns)PRF_CSEND_REAL(partner,buf+lo,ns,tag);
  if(nr)PRF_CRECV_REAL(partner,buf+other_lo,nr,tag);
 }else{
  if(nr)PRF_CRECV_REAL(partner,buf+other_lo,nr,tag);
  if(ns)PRF_CSEND_REAL(partner,buf+lo,ns,tag);
 }
}
static void amr2_allgatherv(real *out,const real *local,const int *off,
                            int total,int rank,int size,int tag)
{
 int g=size,phase,base,j,peer,lo,hi,stride,other,e1,e2;
 lo=off[rank];hi=(rank+1<size)?off[rank+1]:total;
 if(hi>lo)memcpy(out+lo,local,(size_t)(hi-lo)*sizeof(real));
 /* size = odd group length g times a power of two. Each pair in the
  * same group meets once, at phase (local_rank_a + local_rank_b) % g. */
 while((g&1)==0)g/=2;
 base=(rank/g)*g;
 if(g>1)for(phase=0;phase<g;phase++){
  j=phase-(rank-base);
  if(j<0)j+=g;
  peer=base+j;
  if(peer!=rank){
   e2=(peer+1<size)?off[peer+1]:total;
   amr2_swap_block(out,rank,peer,lo,hi,off[peer],e2,tag);
  }
 }
 /* At this point rank owns a complete g-rank contiguous block. Each
  * round exchanges the known block with the adjacent partner group. */
 for(stride=g;stride<size;stride*=2){
  base=(rank/stride)*stride;
  other=((rank/stride)^1)*stride;
  peer=other+(rank-base);
  e1=(base+stride<size)?off[base+stride]:total;
  e2=(other+stride<size)?off[other+stride]:total;
  amr2_swap_block(out,rank,peer,off[base],e1,off[other],e2,tag);
 }
}
#endif
"""
def transform(c):
    def one(x,y):
        nonlocal c
        if c.count(x)!=1:raise ValueError(('missing/non-unique comm anchor',x[:100]))
        c=c.replace(x,y)
    key='/* Called only by synchronized hooks. Zero-owner ranks still participate. */'
    one(key,BLOCK+key)
    key=' off=0;\n for(r=0;r<nn;r++){\n  k=counts[r]*width;'
    before=c.index(key,c.index('static real *pm_gather('))
    after=c.index(' free(counts);return all;',before)
    old=c[before:after]
    one(old,r''' {
 double amr2_start=pm_fast_clock();
#if RP_NODE && PM_AMR2_EXCHANGE
 /* After caps, overflow and allocation gates, reuse the counts vector
  * as offsets in real elements. Final prefix sum is <= INT_MAX. */
 off=0;
 for(r=0;r<nn;r++){k=counts[r]*width;counts[r]=off;off+=k;}
 amr2_allgatherv(all,local,counts,off,rank,nn,5612);
#else
'''+old+r'''#endif
 amr2_exchange_s[1]+=pm_fast_clock()-amr2_start;
 amr2_payload_mb[1]+=(double)(*total)*width*sizeof(real)/1.e6;
 amr2_exchange_n[1]++;
 }
''')
    before=c.index('#if RP_NODE\n if(rank==0){\n  if(count[0])memcpy(pm_fast_global,sendbuf')
    after=c.index('\n pos=0;\n for(i=0;i<pm_nt;i++){',before)
    old=c[before:after]
    one(old,r''' {
 double amr2_start=pm_fast_clock();
#if RP_NODE && PM_AMR2_EXCHANGE
 amr2_allgatherv(pm_fast_global,sendbuf,offset,total,rank,nr,5670);
#else
'''+old+r'''#endif
 amr2_exchange_s[0]+=pm_fast_clock()-amr2_start;
 amr2_payload_mb[0]+=(double)total*sizeof(real)/1.e6;
 amr2_exchange_n[0]++;
 }
''')
    # n is used only by the legacy tree.
    one(' int i=0,k=0,s,r,pos=0,n,rank=pm_rank(),nr=pm_ranks();',
        ' int i=0,k=0,s,r,pos=0,rank=pm_rank(),nr=pm_ranks();\n#if RP_NODE && !PM_AMR2_EXCHANGE && PM_FAST_TREE_BCAST\n int n;\n#endif')
    one('Zero-owner ranks still take all gates and the tree broadcast.', 'Zero-owner ranks still participate in all gates and exchanges.')
    key='static void pm_fast_profile_clear(void)\n{'
    one(key,key+r'''
 amr2_exchange_s[0]=amr2_exchange_s[1]=0.;
 amr2_payload_mb[0]=amr2_payload_mb[1]=0.;
 amr2_exchange_n[0]=amr2_exchange_n[1]=0;''')
    key=' pm_wall_profile_collective();\n if(pm_rank()!=0)return;'
    one(key,key+r'''
 Message("[AMR2 COMM] grouped=%d rank0 dynamic_calls=%lld dynamic_s=%.9g dynamic_replica_MB=%.9g setup_calls=%lld setup_s=%.9g setup_replica_MB=%.9g\n",
  PM_AMR2_EXCHANGE,amr2_exchange_n[0],amr2_exchange_s[0],amr2_payload_mb[0],
  amr2_exchange_n[1],amr2_exchange_s[1],amr2_payload_mb[1]);''')
    return c

def apply(src):
    p=Path(src)/'model.c'
    p.write_text(transform(p.read_text(encoding='utf8')),encoding='utf8',newline='\n')

def verify(size,lengths):
    """Run a strict blocking peer model with byte-identifiable owner payloads."""
    from itertools import accumulate
    offsets=[0,*accumulate(lengths)]
    all_buffers=[[None]*offsets[-1] for i in range(size)]
    streams=[[] for i in range(size)]
    g=size
    while not g&1:g//=2
    for i in range(size):
        def pair(j,a,b,h):
            if j==i:return
            events=[('tx',j,offsets[a],offsets[a+h]),('rx',j,offsets[b],offsets[b+h])]
            streams[i].extend(x for x in (events if i<j else events[::-1]) if x[2]!=x[3])
        all_buffers[i][offsets[i]:offsets[i+1]]=range(offsets[i],offsets[i+1])
        base=i//g*g
        for p in range(g):
            j=base+(p-(i-base))%g
            pair(j,i,j,1)
        h=g
        while h<size:
            a=i//h*h;b=((i//h)^1)*h
            pair(b+i-a,a,b,h)
            h*=2
    moved=0
    while any(streams):
        progress=False
        for i,s in enumerate(streams):
            if not s or s[0][0]!='tx':continue
            _,j,a,b=s[0]
            t=streams[j]
            if not t or t[0]!=('rx',i,a,b):continue
            assert all_buffers[i][a:b]==list(range(a,b))
            assert all_buffers[j][a:b]==[None]*(b-a)
            all_buffers[j][a:b]=all_buffers[i][a:b]
            moved+=b-a
            s.pop(0);t.pop(0);progress=True
        assert progress,('deadlock',size,lengths)
    assert all(x==list(range(offsets[-1])) for x in all_buffers)
    assert moved==offsets[-1]*(size-1)
if __name__=='__main__':
    import random,sys
    rng=random.Random(73224)
    for size in [*range(1,65),96,128]:
        for lengths in [[0]*size,[1]*size,[0]*(size-1)+[24],[rng.randrange(6) for i in range(size)],[rng.choice([0,0,3]) for i in range(size)]]:
            verify(size,lengths)
    if len(sys.argv)>1:transform((Path(sys.argv[1])/'model.c').read_text(encoding='utf8'))
    print("PASS: 330 owner layouts, blocking order, payload and traffic counts")
