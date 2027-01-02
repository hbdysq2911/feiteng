from metrics import *
def locate(n,job,ref='base'):
 def arr(j):
  d=directory(n,j)/'checkpoints/step00000104'
  with h5py.File(str(d)+'.cas.h5') as f:
   u=f['meshes/1/cells/zoneTopology']
   low=u['minId'][:].astype(int)-1;z=u['id'][:]
  with h5py.File(str(d)+'.dat.h5') as f:
   u=f['results/1/phase-1/cells/SV_T/1']; x=u[:]
   a=f['results/1/phase-3/cells/SV_VOF/1'];vap=np.zeros_like(x);vap[int(a.attrs['minId'][0])-1:]=a[:]
  return x,vap,low,z
 t,vv,low,z=arr(job);y,w,lo,zo=arr(ref);assert np.array_equal(low,lo) and np.array_equal(z,zo)
 d=abs(t-y);ids=np.argsort(-d)[:5]
 def row(idx):
  c=int(idx);k=np.searchsorted(low,c,'right')-1
  return dict(zone=int(z[k]),cell=c+1,T=t[c],Tref=y[c],vapor=vv[c],ref_a=w[c],dT=d[c])
 mask=((vv>1.e-5)&(vv<1-1e-5))|((w>1.e-5)&(w<1-1e-5))
 rec=dict(peak=[row(x) for x in ids],in_window=int(mask.sum()),max_in_window=float(d[mask].max()),max_outside=float(d[~mask].max()),over_1mK=int((d>.001).sum()))
 put(v/f'peak_{job}{n}_{ref}.json',json.dumps(rec,indent=2))
 print(n,job,ref,rec['peak'][0],rec['over_1mK'],rec['max_in_window'])
if __name__=='__main__':locate(int(sys.argv[1]),*sys.argv[2:])
