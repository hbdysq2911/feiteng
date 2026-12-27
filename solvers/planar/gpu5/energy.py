"""FP64 heat solver. Always audit the original sparse system on CPU."""
from time import perf_counter
import numpy as np
from scipy.sparse import isspmatrix_csr
from .cuda_csr import Cuda,CSRBatch

class GPUHeat:
    """Use 'with GPUHeat() as engine: x = engine.solve(A,b)' on one thread.
    Callers should revert to CPU on RuntimeError. No previous-step solution is reused.
    """
    def __init__(self,index=0):
        self.gpu=Cuda(index)
        self.batch=None
        self.last={}
    def close(self):
        if self.batch is not None:
            self.batch.close()
            self.batch=None
        self.gpu.close()
    def __enter__(self):return self
    def __exit__(self,*args):self.close()
    def solve(self,A,b):
        start=perf_counter()
        self.last={'accepted':False}
        if not self.gpu.ctx.value:raise RuntimeError('closed')
        if not isspmatrix_csr(A) or A.dtype!=np.float64 or not A.has_canonical_format or A.shape[0]!=A.shape[1]:
            raise TypeError('Expected canonical FP64 thermal CSR matrix')
        b=np.asarray(b)
        if b.shape!=(A.shape[0],) or b.dtype!=np.float64:raise TypeError('Expected FP64 vector')
        diag=A.diagonal()
        cap=A@np.ones_like(b)
        if not (np.isfinite(A.data).all() and np.isfinite(b).all() and np.all(diag>0) and
                np.count_nonzero(A.data>0)==len(b) and np.all(cap>0)):
            raise RuntimeError('Not a strictly diagonally dominant heat M-matrix')
        norm=max(float(np.linalg.norm(b)),1e-30)
        if self.batch is None or not self.batch.match(A):
            if self.batch is not None:self.batch.close()
            self.batch=CSRBatch(self.gpu,A,1,thermal=True)
        d=self.batch
        d.data(np.ascontiguousarray(A.data[None,:]),(b/cap)[None,:],np.ascontiguousarray(b[None,:]),(1/diag)[None,:])
        done=0
        for target in (12,24,48):
            for _ in range(done,target):d.launch(True)
            x=d.download(True)[0]
            r=b-A@x
            rel=float(np.linalg.norm(r)/norm)
            bound=float(np.max(np.abs(r)/cap))
            passed=bool(rel<1e-12 and bound<1e-6 and np.isfinite(x).all())
            self.last=dict(accepted=passed,iterations=target,residual=rel,thermal_bound_K=bound,seconds=perf_counter()-start)
            if passed:return x
            done=target
        raise RuntimeError('CUDA heat solution failed original-system checks: '+str(self.last))

def solve(A,b,index=0):
    with GPUHeat(index) as engine:return engine.solve(A,b)
