from advance5 import *
from remesh5 import adapt
import argparse,tempfile,csv,traceback
def make_folder(prefix):
    b=BASE/'results'; b.mkdir(exist_ok=True)
    p=Path(tempfile.mkdtemp(prefix=prefix+'_',dir=b))
    print(p,flush=True);return p
def rows(file,x):
    with file.open('x',newline='',encoding='utf8') as f:
        wr=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for line in x for k in line)))
        wr.writeheader();wr.writerows(x)
def conv(x):
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,Path):return str(x)
    raise TypeError(type(x))
def write(file,x):
    with file.open('x',encoding='utf8') as stream:json.dump(x,stream,indent=2,default=conv,allow_nan=False)
def short(sc,x,n,dt=HSTEP,heat=None):
    m=March(sc,heat=heat);records=[];s=x.fork()
    for _ in range(n):s,r=m.step(s,dt);records.append(r)
    return s,records

def diffstate(a,b):
    return {key:maxabs(getattr(a,key)-getattr(b,key)) for key in ('a','T','U','q','out','p','af')}|{'wall_max':max(maxabs(getattr(a.wall,k)-getattr(b.wall,k)) for k in a.wall.keys)}
def check():
    p=make_folder('physics')
    sc=Scene();x=sc.initial()
    a,r=short(sc,x,8);a.save(p/'state8.npz',sc.cfg)
    b,r2=short(sc,sc.restore(p/'state8.npz'),4)
    c,rc=short(sc,x,12)
    q=diffstate(b,c)
    print('restart',q,flush=True);write(p/'restart.json',q)
    rows(p/'fixed.csv',rc)
    fine,f,mp,info=adapt(sc,a,p/'fine.npz')
    print('amr',info,flush=True);write(p/'remesh.json',info)
    state,r=short(fine,f,24)
    rows(p/'refined.csv',r)
    print('fine',r[-1]['pressure'],r[-1]['cfl'],flush=True)
    sc2=Scene(cfg=Config(dynamic=True));state2,r=short(sc2,sc2.initial(),10)
    rows(p/'dynamic.csv',r)
    print('dynamic',r[-1]['cap_theta_min_deg'],r[-1]['cap_theta_max_deg'],flush=True)
    for z in [1,4,8,16]:
        try:
            state,r=short(sc,x,48,HSTEP*z)
            rows(p/f'sample{z}.csv',r)
            print(z,r[-1]['pressure'],r[-1]['umax'],max(t['gas_err'] for t in r),flush=True)
        except Exception:traceback.print_exc()
if __name__=='__main__':check()
