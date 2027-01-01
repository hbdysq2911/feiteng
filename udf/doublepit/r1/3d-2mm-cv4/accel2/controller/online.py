"""Read owner fields on the same Windows machine, without writing a CFF each step."""
import mmap,uuid,time,os
import numpy as np
from engine import demand,require
from records import geometry,frame,npz
NC,NW,HEAD=341071,30484,1024
def order(ref,zone,arr):
    # No assumption about Fluent repartition or HDF5 numbering.
    def keys(x,z,shift):
        k=np.floor(x*1.e9+shift).astype('i8')
        return np.lexsort((k[:,2],k[:,1],k[:,0],z))
    for shift in (0.5,0.231,0.798,0.1248):
        a=keys(ref,zone,shift); b=keys(arr[:,:3],arr[:,3],shift)
        if np.array_equal(zone[a],arr[b,3]) and np.max(np.abs(ref[a]-arr[b,:3]))<1.e-12:
            assert np.all(np.max(np.abs(np.diff(ref[a],axis=0)),axis=1)>1.e-12)
            idx=np.empty_like(a);idx[a]=b
            return idx
    raise ValueError('CV4 snapshot coordinates/zone do not match reference mesh')
class OnlineRecords:
    def __init__(self,d,case,ss,nodes):
        require(1<=nodes<=128,'capture rank limit')
        self.d,self.ss,self.grid,self.n=d,ss,ss.name,nodes
        self.g=g=geometry(case);npz(d/'grids'/(ss.name+'.npz'),**g)
        self.key='CV4_'+uuid.uuid4().hex
        self.mm=mmap.mmap(-1,8*(HEAD+8*NC+33*NW),tagname=self.key)
        (ss/'capture.id').write_text(self.key,encoding='ascii')
        np.frombuffer(self.mm,dtype='<f8').fill(np.nan)
        self.ci=self.wi=None
        self.replay_grid=None
    def close(self):
        if self.mm:
            try:self.mm.close()
            except BufferError:pass  # traceback may still hold exported views
            self.mm=None
    def collect(self,s,row,extra=False,write=True):
        start=time.perf_counter();row=dict(row);g=self.g
        d=self.d;step=row['step'];key=f'{step:08d}';n=step-100;t=row['time_s']
        arr=np.frombuffer(self.mm,dtype='<f8')
        h=arr[:8*self.n].reshape(self.n,8)
        require(np.all(h[:,0]==step) and np.max(abs(h[:,1]-t))<1e-12 and np.all(h[:,4]==self.n) and np.array_equal(h[:,5],np.arange(self.n)),'incomplete or stale capture')
        require(h[:,2].sum()==NC and h[:,3].sum()==NW,'owned item counts')
        C=arr[HEAD:HEAD+8*NC].reshape(NC,8);W=arr[HEAD+8*NC:].reshape(NW,33)
        require(np.isfinite(C).all() and np.isfinite(W).all(),'capture gap/nonfinite')
        z=g['zone'];v=g['volume'];L=z!=125;ar=g['area_m2'];wz=g['wall_zone']
        if self.ci is None:
            self.ci=order(g['x_m'],z,C);self.wi=order(g['wall_xyz_m'],wz,W)
        ci=self.ci;wi=self.wi
        require(np.max(abs(C[ci,:3]-g['x_m']))<1e-12 and np.max(abs(W[wi,:3]-g['wall_xyz_m']))<1e-12 and np.array_equal(C[ci,3],z) and np.array_equal(W[wi,3],wz),'mesh mapping changed')
        T=C[ci,4];a=C[ci,5];a[~L]=np.nan
        p=C[ci[L],6];speed=C[ci[L],7];w=W[wi,4:]
        require((w[:,11]==73224).all() and (w[:,-1]==step).all() and abs(w[:,4]-t).max()<1e-12,'wall history')
        require(np.min(p)>0,'pressure')
        ix=np.flatnonzero(L)[np.argmin(p)]
        row.update(pmin_center_x=float(g["x_m"][ix,0]),pmin_center_y=float(g["x_m"][ix,1]),pmin_center_z=float(g["x_m"][ix,2]),pmin_zone=int(z[ix]),grid=self.grid,vapor_m3=float(v[L]@a[L]),pit_outside_m3=float(v[z==206]@a[z==206]),pmax_Pa=float(np.max(p)),umax_m_s=float(np.max(speed)),fluid_Tmin_K=float(T[L].min()),fluid_Tmax_K=float(T[L].max()),Cu_Tmin_K=float(T[~L].min()),Cu_Tmax_K=float(T[~L].max()),delta_max_m=float(w[:,0].max()),film_kg=float(ar@(w[:,0]*w[:,22])),covered_area_m2=float(ar[w[:,0]>0].sum()),film_evap_cum_kg=float(w[:,12].sum()),Qfilm_W=float(ar@w[:,15]),active_faces=int((w[:,0]>0).sum()))
        for k in (35,38,39):
            ii=wz==k;row['Tw'+str(k)+'_K']=float(np.average(w[ii,16],weights=ar[ii]))
        if not write:
            with np.load(d/'wall'/(key+'.npz'),allow_pickle=False) as saved:
                grid=str(saved['grid'])
                require(grid.isidentifier() and int(saved['step'])==step and abs(float(saved['time_s'])-t)<1.e-13,'replay wall clock or grid')
                expected=saved['udm20_48'].T
            if self.replay_grid!=grid:
                with np.load(d/'grids'/(grid+'.npz'),allow_pickle=False) as prev:
                    self.old_index=order(g['wall_xyz_m'],wz,np.c_[prev['wall_xyz_m'],prev['wall_zone']])
                self.replay_grid=grid
            expected=expected[self.old_index]
            discrete=[2,5,6,8,11,14,20,26,28]
            require(np.array_equal(w[:,discrete],expected[:,discrete]),'replay changed discrete film history')
            require(np.max(abs(w[:,4]-expected[:,4]))<1e-13 and np.allclose(w,expected,rtol=1e-7,atol=1e-24),'replay changed face values')
        if write:
            npz(d/'wall'/(key+'.npz'),step=step,time_s=t,grid=self.grid,udm20_48=w.T.copy())
            if n%100==0 or n==1 or extra:npz(d/'fields'/(key+'.npz'),step=step,time_s=t,grid=self.grid,T_K=T,alpha_v=a)
            if n%10==0 or n==1 or extra:frame(d/'frames'/(key+'.png'),g,T,a,row)
        arr.fill(np.nan)  # fail closed on a missing owner next step
        row['record_s']=time.perf_counter()-start
        return row
