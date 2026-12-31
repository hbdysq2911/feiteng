"""Read native CFF results. Use active face pyramids for both simplex and hanging-node volumes."""
import sys, os,json
from pathlib import Path
import h5py,numpy as np

def span(b):return slice(int(b.attrs['minId'][0])-1,int(b.attrs['maxId'][0]))
def unpack(group,n,val=np.nan):
 a=np.full((n,)+next(iter(group.values())).shape[1:],val)
 for b in group.values():a[span(b)]=b[()]
 return a.squeeze()
def topo(z):return {int(k):slice(int(i)-1,int(j)) for k,i,j in zip(z['id'][:],z['minId'][:],z['maxId'][:])}
