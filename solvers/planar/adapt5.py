"""Window-boundary one-level AMR for the supplied 2-D double-pit FV mesh.

refine(original_npz, alpha) returns (grid, mapping); store the grid with
np.savez(..., **grid). IDs are zero-based array indices except face_id,
shadow_face_id, bface_id, and physical zone IDs. No wall or outlet is split.
Transfer of paired face fluxes and pressure re-projection belong to the caller.
"""
from pathlib import Path
import numpy as np

RL, RV, CPL, TS = 998.2, .5542, 4182., 373.12429580541163
CPV = np.polynomial.polynomial.polyval(TS, [1563.0767, 1.6037546, -.0029327841, 3.2161009e-6, -1.1568268e-9])
INTERFACE_EPS = 1.e-5

def _alpha(values, n):
    a = np.asarray(values, dtype=float)
    if a.shape != (n,) or not np.isfinite(a).all() or a.min() < 0 or a.max() > 1:
        raise ValueError("Expected finite vapor fractions in [0,1] on the input grid")
    return a

def _expand(mask, i, j, layers):
    if int(layers) != layers or layers < 0:
        raise ValueError("Require a non-negative integer ring count")
    mask = mask.copy()
    for _ in range(int(layers)):
        left, right = mask[i], mask[j]
        mask[i[right]] = True
        mask[j[left]] = True
    return mask

def _marks(grid, a, rings, protect):
    i, j, z = grid['i'], grid['j'], grid['zone']
    pool = z == 206
    internal = (grid['face_zone'] == 232) & pool[i] & pool[j]
    protected = np.zeros(len(z), dtype=bool)
    protected[grid['bi']] = True
    protected[i[~internal]] = protected[j[~internal]] = True
    ii, jj = i[internal], j[internal]
    protected = _expand(protected, ii, jj, protect)
    # A cut cell OR a jump between pure neighbors identifies a vapor front.
    seed = pool & (a > INTERFACE_EPS) & (a < 1 - INTERFACE_EPS)
    sharp = (a[ii] >= .5) != (a[jj] >= .5)
    seed[ii[sharp]] = seed[jj[sharp]] = True
    mark = _expand(seed, ii, jj, rings) & pool & ~protected
    return np.flatnonzero(mark), seed, protected

def _cross(a,b):
    return a[...,0]*b[...,1] - a[...,1]*b[...,0]

def refine(path, alpha, rings=2, protect=1):
    """Refine pool interface and rings on the ORIGINAL triangular/quad mesh.

    The protection halo excludes all wall, pit-mouth and boundary-adjacent
    cells plus 'protect' extra rings. A second call must start from the base
    topology, e.g. after coarsen(), not reuse a mesh with hanging nodes.
    """
    path = Path(path).resolve()
    with np.load(path, allow_pickle=False) as f:
        g = dict(f)
    i, j, E, Z = g['i'],g['j'],g['edge_nodes'],g['nodes']
    n, nf = len(g['area']), len(i)
    a = _alpha(alpha, n)
    degree = np.bincount(np.r_[i,j,g['bi']], minlength=n)
    if np.any((degree < 3) | (degree > 4)):
        raise ValueError('refine requires the original triangular/quadrilateral mesh')
    marked, seed, protected = _marks(g,a,rings,protect)
    m = len(marked)
    children = np.column_stack([marked, n+np.arange(3*m).reshape(m,3)]).astype(np.int32)
    parent = np.r_[np.arange(n),np.repeat(marked,3)].astype(np.int32)
    mark_pos = np.full(n,-1,np.int32)
    mark_pos[marked] = np.arange(m)
    cut = np.flatnonzero((mark_pos[i]>=0) | (mark_pos[j]>=0))
    nq = int((degree[marked] == 4).sum())
    nodes = np.concatenate((Z,g['mid'][cut],g['xy'][marked[degree[marked]==4]]))
    mid_id = np.arange(len(Z),len(Z)+len(cut),dtype=np.int32)
    centers = iter(range(len(Z)+len(cut),len(nodes)))
    # A refined corner receives both subedges meeting the original vertex.
    rings_by_cell = [[] for _ in range(m)]
    owners = {}
    for k,mid in zip(cut,mid_id):
        u,v = E[k]
        for c in (i[k],j[k]):
            if mark_pos[c] >= 0:
                rings_by_cell[mark_pos[c]].append((int(u),int(v),int(mid)))
    polygons = np.zeros((m,4,4),np.int32)
    nv = degree[marked].astype(np.int32)
    internal = []
    for r,c in enumerate(marked):
        # Original edge node order is CCW w.r.t. owner i and reversed for j.
        sides = rings_by_cell[r]
        lookup = {(min(u,v),max(u,v)):m0 for u,v,m0 in sides}
        vs = np.array(sorted({v for ed in sides for v in ed[:2]}),np.int32)
        if len(sides) != nv[r] or len(vs) != nv[r]:
            raise ValueError(('not a complete unsplit polygon',c))
        dr = nodes[vs]-g['xy'][c]
        vs = vs[np.argsort(np.arctan2(dr[:,1],dr[:,0]))].tolist()
        pts=nodes[vs]-g['xy'][c]
        dv=np.roll(pts,-1,axis=0)-pts
        if np.min(_cross(dv,np.roll(dv,-1,axis=0)))<=0:
            raise ValueError(('nonconvex parent',c))
        mids = [lookup[(min(u,v),max(u,v))] for u,v in zip(vs,vs[1:]+vs[:1])]
        ids = children[r]
        for t,u in enumerate(vs):owners[(int(c),u)]=ids[t]
        if nv[r]==4:
            center=next(centers)
            for t in range(4):
                polygons[r,t] = [vs[t],mids[t],center,mids[t-1]]
                internal.append((mids[t],center,ids[t],ids[(t+1)%4]))
        else:
            for t in range(3):
                polygons[r,t,:3] = [vs[t],mids[t],mids[t-1]]
                internal.append((mids[t],mids[t-1],ids[t],ids[3]))
            polygons[r,3,:3] = mids
            polygons[r,:,3] = polygons[r,:,2]  # repeat only for vectorized area
    area = g['area'][parent].copy()
    xy = g['xy'][parent].copy()
    vv = nodes[polygons]
    if m:
        origin = g['xy'][marked,None,None,:]
        v0 = vv-origin
        v1 = np.roll(v0,-1,axis=2)
        cp = _cross(v0,v1)
        geom = cp.sum(axis=2)*.5
        if geom.min()<=0 or np.max(np.abs(geom.sum(1)/g['area'][marked]-1))>2.e-11:
            raise ArithmeticError('subcell areas do not partition parents')
        xy[children] = origin[:,:,0,:] + ((v0+v1)*cp[...,None]).sum(axis=2)/(6*geom[...,None])
        area[children] = geom
    inner = np.asarray(internal,np.int32).reshape((-1,4))
    fparent = np.r_[np.arange(nf),cut,np.full(len(inner),-1)].astype(np.int32)
    ni = np.r_[i,i[cut],inner[:,2]]
    nj = np.r_[j,j[cut],inner[:,3]]
    for off,f in enumerate(cut):
        for own,allown in ((i,ni),(j,nj)):
            c = int(own[f])
            if mark_pos[c]>=0:
                allown[f] = owners[c,int(E[f,0])]
                allown[nf+off] = owners[c,int(E[f,1])]
    edges = np.concatenate([E,E[cut],inner[:,:2]])
    edges[cut,1] = mid_id
    edges[nf:nf+len(cut),0] = mid_id
    # Preserve all unchanged arrays bit-for-bit, especially zone-62 wall data.
    newf = np.r_[cut,np.arange(nf,len(ni))]
    fids = g['face_id']
    seq = int(max(fids.max(),g['shadow_face_id'].max(),g['bface_id'].max()))+1
    out = dict(g,xy=xy,area=area,zone=g['zone'][parent],nodes=nodes,
               edge_nodes=edges,i=ni,j=nj,
               face_id=np.r_[fids,np.arange(seq,seq+len(ni)-nf,dtype=fids.dtype)],
               shadow_face_id=np.pad(g['shadow_face_id'],(0,len(ni)-nf)),
               face_zone=np.r_[g['face_zone'],np.full(len(ni)-nf,232,dtype=g['face_zone'].dtype)])
    for name in ('length','normal','mid','di','dj'):
        out[name]=g[name][fparent]
    if len(newf):
        a0=nodes[edges[newf,0]]
        a1=nodes[edges[newf,1]]
        delta=a1-a0
        lens=np.linalg.norm(delta,axis=1)
        normals=np.column_stack([delta[:,1],-delta[:,0]])/lens[:,None]
        mid=(a0+a1)*.5
        out['length'][newf]=lens
        out['mid'][newf]=mid
        out['normal'][newf]=normals
        out['di'][newf]=np.sum((mid-xy[ni[newf]])*normals,axis=1)
        out['dj'][newf]=np.sum((xy[nj[newf]]-mid)*normals,axis=1)
        if min(out['di'][newf].min(),out['dj'][newf].min())<=0 or not np.isfinite(normals).all():
            raise ArithmeticError('invalid orientation or distance')
    mapping=dict(path=path,marked=marked,parent=parent,children=children,face_parent=fparent,
                 old_area=g['area'],new_area=area,old_zone=g['zone'],seed=np.flatnonzero(seed),
                 protected=np.flatnonzero(protected & (g['zone']==206)),vertices=vv,nv=nv,
                 face_ratio=out['length']/g['length'][np.maximum(0,fparent)])
    mapping['face_ratio'][fparent<0]=0.
    return out,mapping

def _geometric(m, a, plic):
    z=a[m['parent']].copy()
    ids=m['marked']
    take=np.flatnonzero((a[ids]>INTERFACE_EPS) & (a[ids]<1-INTERFACE_EPS))
    if len(take)==0 or plic is False:return z
    from dynamic_plic import DynamicPLIC, _cut
    geom=DynamicPLIC(m['path']) if plic is True else plic
    if len(geom.area)!=len(a) or not np.array_equal(geom.area,m['old_area']):
        raise ValueError('Use the original grid for parent PLIC reconstruction')
    fr=geom.update(a,eps=INTERFACE_EPS,guard=False)
    pos=np.full(len(a),-1,np.int32)
    pos[fr.host]=np.arange(len(fr.host))
    for r in take:
        c=ids[r]
        loc=pos[c]
        if loc<0:raise ArithmeticError(('missing mixed-cell PLIC',int(c)))
        point=fr.mid[loc];nx,ny=fr.normal[loc]
        cell_area=m['old_area'][c]
        C=m['children'][r]
        frac=np.array([_cut(poly,int(m['nv'][r]),point,np.sqrt(cell_area),nx,ny,0.)[0]
                       for poly in m['vertices'][r]])
        ratios=m['new_area'][C]/cell_area
        values=frac/ratios
        if np.min(values)<-1.e-10 or np.max(values)>1+1.e-10:
            raise ArithmeticError(('out of range PLIC child',int(c)))
        values=np.clip(values,0.,1.)
        residual=a[c]-ratios@values
        if abs(residual)>1.e-8:
            raise ArithmeticError(('PLIC volume correction too large',int(c),residual))
        # Remove only the clipping / parent-offset roundoff, assigning it to
        # a mixed child first to avoid creating ghost sub-threshold pockets.
        room=ratios*((1.-values) if residual>0 else values)
        mixed=(values>1.e-12)&(values<1.-1.e-12)
        target=int(np.argmax(room*(1+mixed*10)))
        if room[target] < abs(residual):target=int(np.argmax(room))
        values[target]=np.clip(values[target]+residual/ratios[target],0.,1.)
        z[C]=values
    return z

def _check(m,alpha,theta,U,old):
    area=m['old_area'] if old else m['new_area']
    zone=m['old_zone'] if old else m['old_zone'][m['parent']]
    a=_alpha(alpha,len(area))
    t,u=np.asarray(theta,dtype=float),np.asarray(U,dtype=float)
    fluid=zone!=125
    if t.shape!=area.shape or not np.isfinite(t).all() or not np.isfinite(u).all():
        raise ValueError('temperature / velocity sizes and finite values required')
    if u.shape==(len(area),2):return a,t,u,False
    if u.shape!=(int(fluid.sum()),2):raise ValueError('wrong velocity size')
    extended=np.zeros((len(area),2));extended[fluid]=u
    return a,t,extended,True

def transfer(mapping,alpha,theta,U,*,plic=True):
    """Conservative prolongation. theta is T-Tsat, U full or fluid-only."""
    m=mapping
    a,t,u,fluidonly=_check(m,alpha,theta,U,True)
    new=_geometric(m,a,plic)
    pid=m['parent']
    vel=u[pid]
    if fluidonly:vel=vel[m['old_zone'][pid]!=125]
    return new,t[pid],vel

def coarsen(mapping,alpha,theta,U):
    """Conservative restriction onto original grid, in the original ordering."""
    m=mapping
    a,t,u,fluidonly=_check(m,alpha,theta,U,False)
    n=len(m['old_area']);ids=m['marked'];C=m['children']
    x=a[:n].copy();y=t[:n].copy();v=u[:n].copy()
    area=m['new_area'][C]
    # Normalize by the actual sum of subareas to remove vertex-roundoff
    # (up to 1e-13 relative). Centered sums preserve constant states exactly.
    delta=a[C]-a[ids,None]
    x[ids]=np.clip(a[ids]+(area*delta).sum(axis=1)/area.sum(axis=1),0.,1.)
    for liquid,gas,target,src in ((RL,RV,v,u),(RL*CPL,RV*CPV,y,t)):
        weight=area*(liquid*(1.-a[C])+gas*a[C])
        den=weight.sum(axis=1)
        if src.ndim==2:weight=weight[...,None];den=den[...,None]
        target[ids]=src[ids]+(weight*(src[C]-src[ids,None])).sum(axis=1)/den
    if fluidonly:v=v[m['old_zone']!=125]
    return x,y,v

def regrid(old_map,new_map,alpha,theta,U,*,plic=True):
    """Old refined mesh -> new refined mesh on the same base grid.

    Common refined parents use identical deterministic subcell ordering:
    those fields are copied exactly, not geometrically reconstructed again.
    This function does not migrate face histories or pressure corrections.
    """
    if old_map['path']!=new_map['path'] or not np.array_equal(old_map['old_area'],new_map['old_area']):
        raise ValueError('Different base grids')
    base=coarsen(old_map,alpha,theta,U)
    x,y,v=transfer(new_map,*base,plic=plic)
    _,old,new=np.intersect1d(old_map['marked'],new_map['marked'],assume_unique=True,return_indices=True)
    before=old_map['children'][old].ravel()
    after=new_map['children'][new].ravel()
    x[after]=np.asarray(alpha)[before]
    y[after]=np.asarray(theta)[before]
    if len(v)!=len(x):
        before=(old_map['old_zone'][old_map['parent']]!=125).cumsum()[before]-1
        after=(new_map['old_zone'][new_map['parent']]!=125).cumsum()[after]-1
    v[after]=np.asarray(U)[before]
    return x,y,v

