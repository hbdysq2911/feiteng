"""Offline, cell-centred, full-diameter cross section. Read only the accepted branch."""
import sys,json,zlib,struct,sqlite3,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from records_r1 import branch
from server import ROOT,read,IDS

def pixel_cells(m,n=250):
    # label the cell immediately under each upper edge crossing, including material boundaries.
    f=m.live_faces
    a,b=m.xy[m.edges[f]].transpose(1,0,2)
    high=b[:,1]>a[:,1]
    cell=np.where(high,m.c0[f],m.c1[f])
    z=np.linspace(.020,.008,round(2.4*n),endpoint=False)-.0025/n
    arr=np.empty((len(z),n),np.int32)
    for j in range(n):
        y=.005*(j+.5)/n
        k=(cell>=0)&((a[:,1]>y)!=(b[:,1]>y))
        x=a[k,0]+(y-a[k,1])*(b[k,0]-a[k,0])/(b[k,1]-a[k,1])
        order=x.argsort();up=np.searchsorted(x[order],z)
        if up.max()>=len(order):raise ValueError('Uncovered cross-section')
        arr[:,j]=cell[k][order[up]]
    if not np.all(m.live[arr]):raise ValueError('Inactive pixel')
    return np.column_stack([arr[:,::-1],arr])
def png(rgb):
    def chunk(kind,data):
        return struct.pack('>I',len(data))+kind+data+struct.pack('>I',zlib.crc32(kind+data))
    h,w=rgb.shape[:2]
    return b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',w,h,8,2,0,0,0))+chunk(b'IDAT',
            zlib.compress(b''.join(b'\0'+row.tobytes() for row in rgb),2))+chunk(b'IEND',b'')
def frame(m,T,av,p):
    px=pixel_cells(m)
    def map_rgb(f,A,B):
        return np.asarray(np.array(A)+(np.array(B)-A)*np.clip(f[...,None],0.,1.),np.uint8)
    gas=map_rgb(np.nan_to_num(av[px]),[19,59,97],[255,166,47])
    gas[m.zones[px]==111]=[148,102,79]
    temp=map_rgb((T[px]-373.15)/5,[30,87,142],[237,70,28])
    p.write_bytes(png(np.column_stack([gas,temp])))
def timeline(job):
    out=job/'out'
    if not (out/'resume.json').exists():return
    d=read(out/'resume.json')
    deck=[]
    with sqlite3.connect(out/'accepted.sqlite') as db:
        for rid,row in branch(db,d['head']):
            if 'field' not in row:continue
            path=(job/row['field']).with_suffix('.png')
            if path.exists():deck.append([row['step'],row['age_ms'],row['pit_mm3'],str(path.relative_to(job).as_posix())])
    if not deck:return
    template=(ROOT/'viewer.html').read_text('utf8')
    tmp=job/'preview.next'
    tmp.write_text(template.replace('@NAME@',job.name).replace('@DECK@',json.dumps(deck)),'utf8')
    os.replace(tmp,job/'preview.html')
    print(job.name,len(deck),'frames')
if __name__=='__main__':
    for i in IDS:timeline(ROOT/'cases'/i)
