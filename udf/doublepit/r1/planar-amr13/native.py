"""Fluent mesh-only acceptance and CFF readback. No initialization or solution steps."""
from pathlib import Path
import sys,json,os,h5py,re,hashlib
import ansys.fluent.core as pf
pf.utils.search=lambda *a,**k:[]
def probe(root,n):
 d=root.resolve();info=json.loads((d/'mesh.json').read_text())
 if hashlib.sha256((d/'grid.msh').read_bytes()).hexdigest()!=info['sha256'] or info['bad_paths']:raise ValueError(info)
 dim=info['dimension']
 if (d/'grid.cas.h5').exists():raise FileExistsError(d)
 s=pf.launch_fluent(fluent_path=str(Path(os.environ['AWP_ROOT251'])/'fluent/ntbin/win64/fluent.exe'),product_version='25.1',dimension=dim,precision='double',processor_count=n,mode='solver',ui_mode='no_gui',cwd=str(d),start_timeout=180,start_transcript=False,start_watchdog=False)
 try:
  a=s.settings
  a.file.start_transcript(file_name=(d/'mesh.trn').as_posix())
  a.file.read_mesh(file_name=(d/'grid.msh').as_posix())
  s.tui.mesh.check()
  s.tui.mesh.quality()
  print(a.setup.cell_zone_conditions.fluid.get_object_names(),a.setup.boundary_conditions.wall.get_object_names(),flush=True)
  a.file.write_case(file_name=(d/'grid.cas.h5').as_posix())
 finally:s.exit(timeout=20,timeout_force=True,wait=12)
 readback(d,n)
def readback(d,n):
 txt=(d/'mesh.trn').read_text(errors='replace')
 with h5py.File(d/'grid.cas.h5') as f:
  m=f['meshes/1'];res={}
  for kind in ('cells','faces'):
   t=m[kind+'/zoneTopology']
   res[kind]={k:{key:int(t[key][j]) for key in ['id','minId','maxId','zoneType','c0','c1','shadowZoneId'] if key in t} for j,k in enumerate(t['name'][0].decode().split(';'))}
  res['ranks']=n;res['sha256']=hashlib.sha256((d/'grid.cas.h5').read_bytes()).hexdigest()
  print(json.dumps(res,indent=1),flush=True)
  (d/'topology.json').write_text(json.dumps(res,indent=2))
 if re.search(r'negative volume|negative cell|failed mesh|Error:|left-handed|[1-9]\d* faces with invalid',txt,re.I):raise ValueError('check log')
if __name__=='__main__':probe(Path(sys.argv[1]),int(sys.argv[2]))
