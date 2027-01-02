"""Read after native paired write. VOF and T are sampled in exact z=0 tetrahedron cuts."""
import sys,os,csv,io,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from engine import read,emit,sha,clock,pair,require
from meshread import topo,unpack,span,h5py,np
from PIL import Image,ImageDraw,ImageFont
def npz(p,**fields):
 temp=p.with_suffix('.writing')
 with temp.open('wb') as f:np.savez_compressed(f,**fields)
 os.replace(temp,p)
def walls(f,wi):
 w=np.full((len(wi),29),np.nan)
 for b in f['results/1/phase-1/faces/SV_UDM_I'].values():
  s=span(b);ids=(wi>=s.start)&(wi<s.stop)
  if not ids.any():continue
  lo=wi[ids].min();hi=wi[ids].max()
  w[ids]=b[lo-s.start:hi+1-s.start,20:49][wi[ids]-lo]
 return w
def frame(path,g,T,av,row):
 vapor=g['x_m'][av>1e-5]
 wide=len(vapor)>0 and (np.max(vapor[:,1])>=.002 or np.max(abs(vapor[:,0]))>=.0027)
 grid=g['overview' if wide else 'raster']
 bounds='x = -10 ... 10 mm     |     y = -2 ... 10 mm' if wide else 'x = -2.8 ... 2.8 mm     |     y = -1.2 ... 2.16 mm'
 cz=g['zone'][grid];a=np.nan_to_num(av[grid])
 col=np.array([[22,50,112],[25,135,187],[39,198,173],[251,218,83],[234,107,38],[173,24,42]])
 def cm(x):
  u=np.arange(6)/5.
  return np.stack([np.interp(x,u,y) for y in col.T],axis=2).astype('uint8')
 def rgb():
  v=cm(a);v[cz==125]=[167,130,90];return v
 img=Image.new('RGB',(1730,638),'#F7F9FC')
 img.paste(Image.fromarray(rgb()),(15,72));img.paste(Image.fromarray(cm((T[grid]-373.15)/5)),(875,72))
 d=ImageDraw.Draw(img)
 try:font=ImageFont.truetype('segoeui.ttf',22);bold=ImageFont.truetype('segoeuib.ttf',24)
 except OSError:font=bold=ImageFont.load_default()
 for x,title,spanlabel in [(15,'Vapor volume fraction   |   Cu shown in brown','0.0                              1.0'),(875,'Temperature   |   K','373.15                    378.15')]:
  d.text((x,18),title,font=bold,fill='#153659')
  img.paste(Image.fromarray(cm(np.linspace(0,1,256)[None,:])).resize((256,8)),(x+561,19))
  d.text((x+562,29),spanlabel,font=font,fill='#153659')
 d.text((16,590),'AMR1     z = 0 mm     |     '+bounds+'     |     Step %d     |     Age %.6f us     |     dt %.4f ns     |     p_min %.2f kPa'%(row['step'],row['age_ms']*1000,row['dt_s']*1e9,row['pabs_min_Pa']/1.e3),font=font,fill='#173656')
 # Display colour range only. No numerical clipping in stored arrays.
 temp=path.with_suffix('.writing')
 img.save(temp,format='PNG',compress_level=3);os.replace(temp,path)
def dirs(d):
 for x in ('wall','fields','frames','stats','checkpoints','rolling','sessions','grids'):(d/x).mkdir(exist_ok=True,parents=True)
def csvfile(d,rows):
 if not rows:return
 dest=d/'monitor.csv';tmp=d/'monitor.cache'
 with tmp.open('w',encoding='utf-8-sig',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
 os.replace(tmp,dest)
