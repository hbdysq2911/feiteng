"""Symmetric recursive pressure V cycles on an unmodified fine matrix."""
import numpy as np
from scipy.sparse import csr_matrix,diags,triu
from scipy.sparse.linalg import splu,LinearOperator

def unit(label):
    n=len(label)
    return csr_matrix((np.ones(n),label,np.arange(n+1,dtype='i4')),shape=(n,1+int(label.max())))

def independent(A,seed):
    # A symmetric strength graph. High-degree roots first, reproducible ties.
    n=A.shape[0]
    upper=triu(A,1,format='coo')
    d=A.diagonal()
    ok=-upper.data>.045*np.sqrt(d[upper.row]*d[upper.col])
    a,b=upper.row[ok],upper.col[ok]
    degree=np.bincount(a,minlength=n)+np.bincount(b,minlength=n)
    rank=degree*(n+1)+np.random.default_rng(seed).permutation(n)
    label=np.full(n,-1,'i4')
    root=np.zeros(n,bool)
    while (label<0).any():
        use=(label[a]<0)&(label[b]<0)
        i,j=a[use],b[use]
        high=rank.copy()
        np.maximum.at(high,i,rank[j]);np.maximum.at(high,j,rank[i])
        pick=(label<0)&(high==rank)
        root|=pick
        label[pick]=np.flatnonzero(pick)
        u,w=pick[i],pick[j]
        np.maximum.at(label,j[u],i[u]);np.maximum.at(label,i[w],j[w])
    return root,np.cumsum(root,dtype='i4')[label]-1

def transfer(A,kind,seed):
    root,label=independent(A,seed)
    if kind=='direct':
        # Interpolate only from coarse neighbours using nonnegative weights.
        W=-A[:,root].tocsr()
        W.data=np.maximum(W.data,0.)
        W=diags((~root).astype(float))@W
        W.eliminate_zeros()
        if np.max(np.diff(W.indptr))>4:
            # Keep four strongest off-diagonals, preserve constants exactly.
            x=W.tocoo()
            order=np.lexsort((-x.data,x.row))
            start=W.indptr[x.row[order]]
            take=order[np.arange(len(order))-start<4]
            W=csr_matrix((x.data[take],(x.row[take],x.col[take])),shape=W.shape)
        rows=np.flatnonzero(root)
        C=csr_matrix((np.ones(len(rows)),(rows,np.arange(len(rows)))),shape=W.shape)
        B=(W+C).tocsr()
        weights=np.asarray(B.sum(axis=1)).ravel()
        assert np.all(weights>0)
        B.data*=np.repeat(1./weights,np.diff(B.indptr))
        return B
    # Compress graph labels twice before one damped Jacobi prolongation.
    H=unit(label)
    if A.shape[0]>3000:
        coarse=(H.T@(A@H)).tocsr()
        _,second=independent(coarse,seed+121)
        H=unit(second[label])
    P=(H-diags(damping(A))@(A@H)).tocsr()
    P.eliminate_zeros()
    return P

def damping(A):
    d=A.diagonal()
    if not np.all(d>0):raise ValueError('nonpositive diagonal')
    bound=np.max(np.asarray(abs(A).sum(axis=1)).ravel()/d)
    return (4./(3.*bound))/d

class Hierarchy:
    def __init__(self,A,mode='direct',sweeps=1,limit=550,levels=12):
        self.kind=mode;self.ns=sweeps
        self.mats=[];self.P=[];self.R=[];self.weights=[]
        total=A.nnz
        while True:
            self.mats.append(A)
            if A.shape[0]<=limit:break
            if len(self.mats)>levels:raise ArithmeticError('insufficient coarsening')
            P=transfer(A,mode,13+len(self.mats))
            if P.shape[1]>=A.shape[0]:raise ArithmeticError('transfer not coarsening')
            R=P.T.tocsr()
            self.P.append(P);self.R.append(R);self.weights.append(damping(A))
            K=(R@(A@P)).tocsr()
            A=((K+K.T)*.5).tocsr()
            A.eliminate_zeros();A.sort_indices()
            total+=A.nnz
            if total>9*self.mats[0].nnz:raise MemoryError('operator complexity guard')
        if len(self.mats)<3:raise ArithmeticError('hierarchy must be recursive')
        self.lu=splu(A.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,
                     options=dict(SymmetricMode=True))
        if np.any(self.lu.U.diagonal()<=0):raise ArithmeticError('indefinite coarsest level')
        self.calls=0

    def cycle(self,level,b):
        if level==len(self.P):
            self.calls+=1
            return self.lu.solve(b)
        A=self.mats[level];w=self.weights[level]
        x=w*b
        for _ in range(self.ns-1):x+=w*(b-A@x)
        defect=b-A@x
        update=self.cycle(level+1,self.R[level]@defect)
        x+=self.P[level]@update
        for _ in range(self.ns):x+=w*(b-A@x)
        return x

    def asop(self):
        return LinearOperator(self.mats[0].shape,matvec=lambda b:self.cycle(0,b),dtype='f8')

    def describe(self):
        return dict(mode=self.kind,sweeps=self.ns,sizes=[int(m.shape[0]) for m in self.mats],
                    nnz=[int(m.nnz) for m in self.mats],prolongation_nnz=[int(p.nnz) for p in self.P],
                    operator_complexity=sum(m.nnz for m in self.mats)/self.mats[0].nnz)
