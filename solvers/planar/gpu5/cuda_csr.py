"""NVIDIA Driver API, FP64, pure Python + bundled PTX. One context per
standalone probe thread. Do not share a context between time lanes.
GPU does not hold the state of the CFD solver."""
import ctypes as C
import os,threading
import numpy as np
from scipy.sparse import isspmatrix_csr

# One CUDA thread per cell. y block indexes independent matrices with shared topology.
# Separate round-to-nearest multiply and add to preserve CPU CSR accumulation order.
PTX = r"""
.version 6.0
.target sm_60
.address_size 64
.visible .entry point(
.param .u64 prows, .param .u64 pcols, .param .u64 pdata,
.param .u64 px, .param .u64 py, .param .u64 pb, .param .u64 pinv,
.param .u32 pn, .param .u32 pnz, .param .u32 relax
)
{
.reg .pred %p<4>;
.reg .b32 %r<18>;
.reg .b64 %rd<26>;
.reg .f64 %d<15>;
ld.param.u32 %r1,[pn];
mov.u32 %r2,%ctaid.x;
mov.u32 %r3,%ntid.x;
mov.u32 %r4,%tid.x;
mad.lo.u32 %r5,%r2,%r3,%r4;
setp.ge.u32 %p0,%r5,%r1;
@%p0 bra end;
mov.u32 %r6,%ctaid.y;
ld.param.u32 %r7,[pnz];
mul.lo.u32 %r8,%r1,%r6;
mul.lo.u32 %r9,%r7,%r6;
add.u32 %r10,%r8,%r5;
mul.wide.u32 %rd1,%r10,8;
ld.param.u64 %rd2,[prows];
ld.param.u64 %rd3,[pcols];
ld.param.u64 %rd4,[pdata];
ld.param.u64 %rd5,[px];
ld.param.u64 %rd6,[py];
mul.wide.u32 %rd7,%r5,4;
add.u64 %rd8,%rd2,%rd7;
ld.global.u32 %r11,[%rd8];
ld.global.u32 %r12,[%rd8+4];
mov.f64 %d0,0d0000000000000000;
row:
setp.ge.u32 %p1,%r11,%r12;
@%p1 bra reduce;
mul.wide.u32 %rd9,%r11,4;
add.u64 %rd10,%rd3,%rd9;
ld.global.u32 %r13,[%rd10];
add.u32 %r14,%r11,%r9;
mul.wide.u32 %rd11,%r14,8;
add.u64 %rd12,%rd4,%rd11;
ld.global.f64 %d1,[%rd12];
add.u32 %r15,%r13,%r8;
mul.wide.u32 %rd13,%r15,8;
add.u64 %rd14,%rd5,%rd13;
ld.global.f64 %d2,[%rd14];
mul.rn.f64 %d3,%d1,%d2;
add.rn.f64 %d0,%d0,%d3;
add.u32 %r11,%r11,1;
bra row;
reduce:
ld.param.u32 %r16,[relax];
setp.eq.u32 %p2,%r16,0;
@%p2 bra result;
ld.param.u64 %rd15,[pb];
ld.param.u64 %rd16,[pinv];
add.u64 %rd17,%rd15,%rd1;
add.u64 %rd18,%rd16,%rd1;
add.u64 %rd19,%rd5,%rd1;
ld.global.f64 %d4,[%rd17];
ld.global.f64 %d5,[%rd18];
ld.global.f64 %d6,[%rd19];
sub.rn.f64 %d7,%d4,%d0;
mul.rn.f64 %d8,%d7,%d5;
add.rn.f64 %d0,%d6,%d8;
result:
add.u64 %rd20,%rd6,%rd1;
st.global.f64 [%rd20],%d0;
end:
ret;
}
"""

class Cuda:
    """Construct and close in one thread, using the with statement."""
    def __init__(self,index=0):
        self.thread=threading.get_ident()
        if C.sizeof(C.c_void_p)!=8: raise RuntimeError("64-bit process required")
        self.lib=C.WinDLL("nvcuda.dll") if os.name=='nt' else C.CDLL("libcuda.so.1")
        self.call("cuInit",0)
        dev=C.c_int()
        self.call('cuDeviceGet',C.byref(dev),index)
        buf=C.create_string_buffer(256)
        self.call('cuDeviceGetName',buf,256,dev)
        version=C.c_int()
        self.call('cuDriverGetVersion',C.byref(version))
        def attr(key):
            value=C.c_int()
            self.call('cuDeviceGetAttribute',C.byref(value),key,dev)
            return value.value
        self.info=dict(device=buf.value.decode(),index=index,driver=version.value,cc=[attr(75),attr(76)],SMs=attr(16))
        if self.info['cc'][0]<6:raise RuntimeError('PTX targets compute capability 6.0 and above')
        self.ctx,self.module,self.fn=C.c_void_p(),C.c_void_p(),C.c_void_p()
        self.call('cuCtxCreate_v2',C.byref(self.ctx),0,dev)
        self.in_use=0;self.peak=0
        try:
            self.call('cuModuleLoadData',C.byref(self.module),C.c_char_p(PTX.encode('ascii')))
            self.call('cuModuleGetFunction',C.byref(self.fn),self.module,C.c_char_p(b'point'))
        except BaseException:
            self.close()
            raise
    def call(self,name,*args):
        if threading.get_ident()!=self.thread:raise RuntimeError('GPU context thread mismatch')
        status=getattr(self.lib,name)(*args)
        if status:
            reason=C.c_char_p()
            self.lib.cuGetErrorString(status,C.byref(reason))
            raise RuntimeError((name,status,reason.value))
    def sync(self):self.call('cuCtxSynchronize')
    def close(self):
        if self.ctx.value:
            self.call('cuCtxDestroy_v2',self.ctx)
            self.ctx=C.c_void_p()
    def __enter__(self):return self
    def __exit__(self,*args):self.close()

class CSRBatch:
    """A single graph with 1..B different copies of FP64 coefficients."""
    def __init__(self,gpu,A,B=1,thermal=False):
        if not isspmatrix_csr(A) or A.shape[0]!=A.shape[1] or not A.has_canonical_format:
            raise TypeError('Expected canonical square scipy CSR matrix')
        A.check_format(full_check=True)
        self.gpu=gpu
        self.n,self.nz,self.B=A.shape[0],A.nnz,int(B)
        self.thermal=thermal
        if min(self.B,self.n,self.nz)<1 or self.B>64 or max(self.n,self.nz)*self.B>=2**31:raise ValueError('Unsupported dimensions')
        self.allocs={}
        self.rows=np.array(A.indptr,dtype=np.int32)
        self.cols=np.array(A.indices,dtype=np.int32)
        try:
            self.r=self.alloc(self.rows.nbytes); self.c=self.alloc(self.cols.nbytes)
            self.a=self.alloc(self.nz*self.B*8)
            self.x=self.alloc(self.n*self.B*8);self.y=self.alloc(self.n*self.B*8)
            self.b=self.alloc(self.n*self.B*8) if thermal else C.c_uint64()
            self.inv=self.alloc(self.n*self.B*8) if thermal else C.c_uint64()
            self.put(self.r,self.rows);self.put(self.c,self.cols)
        except BaseException:
            self.close()
            raise
    def match(self,A):
        return A.shape==(self.n,self.n) and np.array_equal(A.indptr,self.rows) and np.array_equal(A.indices,self.cols)
    def alloc(self,size):
        if self.gpu.in_use+size>192*1024**2:raise MemoryError('GPU buffer cap is 192 MiB')
        ptr=C.c_uint64()
        self.gpu.call("cuMemAlloc_v2",C.byref(ptr),C.c_size_t(size))
        self.gpu.in_use+=size
        self.gpu.peak=max(self.gpu.peak,self.gpu.in_use)
        self.allocs[ptr.value]=size
        return ptr
    def put(self,device_ptr,arr):
        if not arr.flags.c_contiguous or self.allocs.get(device_ptr.value)!=arr.nbytes:raise ValueError('Invalid data buffer')
        self.gpu.call("cuMemcpyHtoD_v2",device_ptr,C.c_void_p(arr.ctypes.data),C.c_size_t(arr.nbytes))
    def data(self,a,x,b=None,inv=None):
        for ptr,val,size in [(self.a,a,self.nz),(self.x,x,self.n),(self.b,b,self.n),(self.inv,inv,self.n)]:
            if not ptr.value:
                if val is not None:raise ValueError('No thermal buffers')
                continue
            if val is None or val.dtype!=np.float64 or val.shape!=(self.B,size):raise ValueError('Expected FP64 [batch, rows] or [batch, nnz]')
            self.put(ptr,val)
    def launch(self,jacobi=False):
        if not self.allocs or (jacobi and not self.thermal):raise ValueError('Invalid kernel parameters')
        a=[self.r,self.c,self.a,self.x,self.y,self.b,self.inv,C.c_uint32(self.n),C.c_uint32(self.nz),C.c_uint32(int(jacobi))]
        argv=(C.c_void_p*len(a))(*(C.addressof(p) for p in a))
        self.gpu.call('cuLaunchKernel',self.gpu.fn,(self.n+127)//128,self.B,1,128,1,1,0,None,argv,None)
        if jacobi:self.x,self.y=self.y,self.x
    def download(self,jacobi=False):
        dest=np.empty((self.B,self.n))
        self.gpu.call("cuMemcpyDtoH_v2",C.c_void_p(dest.ctypes.data),self.x if jacobi else self.y,C.c_size_t(dest.nbytes))
        return dest
    def close(self):
        for ptr,n in list(self.allocs.items()):
            self.gpu.call("cuMemFree_v2",C.c_uint64(ptr))
            self.gpu.in_use-=n
            del self.allocs[ptr]
    def __enter__(self):return self
    def __exit__(self,*args):self.close()
