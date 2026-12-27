"""Slot-major ELL layout. The per-cell loop is unrolled by the driver.
Useful only for very narrow stencil matrices. Exact same sorted CSR arithmetic.
"""
import ctypes as C
from time import perf_counter
import numpy as np
from scipy.sparse import isspmatrix_csr
from .cuda_csr import Cuda, CSRBatch, PTX
from .energy import GPUHeat

def unroll(width):
    if not 1<=width<=12:raise ValueError('ELL stencil too wide')
    # lane = y block, cell i = %r5, column stride = %r1, same x base as CSR
    first,last=PTX.split('mul.wide.u32 %rd7,')[0],PTX.split('reduce:\n')[1]
    intro='mov.f64 %d0,0d0000000000000000;\nmov.u32 %r11,%r5;\n'
    slot=r"""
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
add.u32 %r11,%r11,%r1;
"""
    return first+intro+slot*width+last

class ELLBatch(CSRBatch):
    """Use a dedicated context. Only one active layout per context.
    Matrix sparsity may change between calls, in which case reconstruct the batch."""
    def __init__(self,gpu,A,B=1,thermal=False):
        if not isspmatrix_csr(A) or A.shape[0]!=A.shape[1] or not A.has_canonical_format:
            raise TypeError('Expected canonical square scipy CSR matrix')
        A.check_format(full_check=True)
        self.gpu=gpu
        self.n,self.B=A.shape[0],int(B)
        self.width=int(np.max(np.diff(A.indptr)))
        self.nz=self.n*self.width
        self.thermal=thermal
        if min(self.B,self.n,self.nz)<1 or self.B>64 or self.nz*self.B>=2**31:raise ValueError('Invalid dimensions')
        self.allocs={}
        self.rows=np.array(A.indptr,dtype=np.int32)
        self.cols=np.array(A.indices,dtype=np.int32)
        template=unroll(self.width)
        self.module=C.c_void_p()
        self.fn=C.c_void_p()
        try:
            gpu.call('cuModuleLoadData',C.byref(self.module),C.c_char_p(template.encode('ascii')))
            gpu.call('cuModuleGetFunction',C.byref(self.fn),self.module,C.c_char_p(b'point'))
            self.r=C.c_uint64(0)
            self.c=self.alloc(self.nz*4)
            self.a=self.alloc(self.nz*self.B*8)
            self.x=self.alloc(self.n*self.B*8);self.y=self.alloc(self.n*self.B*8)
            self.b=self.alloc(self.n*self.B*8) if thermal else C.c_uint64()
            self.inv=self.alloc(self.n*self.B*8) if thermal else C.c_uint64()
            self.map=(self.rows[None,:-1]+np.arange(self.width)[:,None]).ravel()
            self.invalid=np.flatnonzero((self.map.reshape(self.width,self.n)>=self.rows[None,1:]).ravel())
            self.map[self.invalid]=0
            self.put(self.c,self.cols[self.map])
        except BaseException:
            self.close()
            raise
    def pack(self,a):
        if a.shape!=(self.B,self.cols.size) or a.dtype!=np.float64:raise ValueError('Wrong data for ELL pack')
        packed=np.take(a,self.map,axis=1,mode='clip')
        packed[:,self.invalid]=0.
        return packed
    def data(self,a,x,b=None,inv=None):
        super().data(self.pack(a),x,b,inv)
    def launch(self,jacobi=False):
        default=self.gpu.fn
        try:
            self.gpu.fn=self.fn
            super().launch(jacobi)
        finally:self.gpu.fn=default
    def close(self):
        super().close()
        if self.module.value:
            self.gpu.call('cuModuleUnload',self.module)
            self.module=C.c_void_p()

class ELLHeat(GPUHeat):
    def solve(self,A,b):
        # Install a new layout whenever the AMR connectivity changes.
        if not self.gpu.ctx.value:raise RuntimeError('closed')
        if self.batch is None or not self.batch.match(A):
            if self.batch is not None:self.batch.close()
            self.batch=None
            self.batch=ELLBatch(self.gpu,A,1,thermal=True)
        return super().solve(A,b)
