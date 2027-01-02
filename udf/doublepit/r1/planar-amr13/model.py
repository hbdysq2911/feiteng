from pathlib import Path
import shutil,sys,subprocess,hashlib,json
s=Path(__file__).resolve().parent;w=s.parents[1];v=w/'validation/stage13';r=w/'runs/stage13';root=w.parents[1]
a=root/'04_Analysis/DoubleB6/stage13';rel=root/'08_Releases/DoubleB6';ac=s.parent/'accel2/fast'
def rd(p):return p.read_text('utf8')
def put(p,x):p.write_bytes(('\n'.join(z.rstrip() for z in x.strip('\n').splitlines())+'\n').encode('utf8'))
def sub(x,old,new,n=1):
 assert x.count(old)==n,(old[:70],x.count(old))
 return x.replace(old,new)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get(p):return json.loads(p.read_bytes())
prev=s.parent/'stage11';prior=w/'runs/stage11'
