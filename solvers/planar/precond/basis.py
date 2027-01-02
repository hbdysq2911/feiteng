"""Build a smaller coarse space by combining the frozen far-field parent labels.
All combinations are algebraic. No physical field is ever coarsened.
"""
import numpy as np
from scipy.sparse import triu,csr_matrix,diags
from scipy.sparse.linalg import splu,LinearOperator

def tentative(idx):
    n=len(idx)
    return csr_matrix((np.ones(n),idx,np.arange(n+1,dtype='i4')),shape=(n,int(idx.max())+1))

def group(A):
    n=A.shape[0]
    edges=triu(A,1,format='coo')
    diagonal=A.diagonal()
    # Prefer graph edges not suppressed by large density jumps.
    cond=-edges.data>.035*np.sqrt(diagonal[edges.row]*diagonal[edges.col])
    u,v=edges.row[cond],edges.col[cond]
    idx=np.full(n,-1,dtype='i4')
    rank=np.random.default_rng(12).permutation(n).astype('i4')
    while (idx<0).any():
        use=(idx[u]<0)&(idx[v]<0)
        i,j=u[use],v[use]
        high=rank.copy()
        np.maximum.at(high,i,rank[j]);np.maximum.at(high,j,rank[i])
        center=(idx<0)&(high==rank)
        idx[center]=np.flatnonzero(center)
        # When two centers reach a node, deterministic largest center ID wins.
        use_i=center[i];use_j=center[j]
        np.maximum.at(idx,j[use_i],i[use_i])
        np.maximum.at(idx,i[use_j],j[use_j])
    return np.unique(idx,return_inverse=True)[1].astype('i4')

def direct(A,inv,idx,Ac,mem,mode):
    # Compress the *labels* before constructing a TWO-level operator.
    # No intermediate grid is traversed in any Krylov iteration.
    sizes=[Ac.shape[0]]
    while Ac.shape[0]>3500:
        mapping=group(Ac)
        H=tentative(mapping)
        idx=mapping[idx]
        Ac=(H.T@(Ac@H)).tocsr()
        sizes.append(Ac.shape[0])
        assert sizes[-1]<sizes[-2]
    del Ac
    H=tentative(idx)
    P=(H-diags((2./3.)*inv)@(A@H)).tocsr()
    P.eliminate_zeros()
    R=P.T.tocsr()
    K=(R@(A@P)).tocsc()
    K=((K+K.T)*.5).tocsc()
    mem()
    # Small Galerkin matrix, SPD by construction. No numerical pivoting.
    solver=splu(K,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options=dict(SymmetricMode=True))
    assert np.all(solver.U.diagonal()>0.)
    mem()
    if mode=='add':
        def mv(v):
            return inv*v+P@solver.solve(R@v)
    elif mode=='sym':
        w=(2./3.)*inv
        def mv(v):
            x=w*v
            x+=P@solver.solve(R@(v-A@x))
            return x+w*(v-A@x)
    else:raise ValueError(mode)
    return LinearOperator(A.shape,matvec=mv,dtype='f8'),dict(label_counts=sizes,nc=K.shape[0],P_nnz=P.nnz,K_nnz=K.nnz)
