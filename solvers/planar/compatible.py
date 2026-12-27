"""Material constants and finite-volume weights for the planar solver."""
from graph import *
from argparse import ArgumentParser
L=998.2;V=.5542;CL=4182.;KL=.6;KV=.0261;KC=387.6
TS=373.12429580541163;H=2256400.;K=.12196238460574935;RI=1/(K*H)
CV=np.polynomial.polynomial.polyval(TS,[1563.0767,1.6037546,-.0029327841,3.2161009e-6,-1.1568268e-9])
def add(n,k,a):return np.bincount(k,weights=a,minlength=n)
def diff(n,i,j,q):return add(n,i,q)-add(n,j,q)
def maxabs(x):return float(np.max(np.abs(x)))

class Mesh:
    def weights(self,alpha):
        rho=L*(1-alpha)+V*alpha
        w=self.LF/(self.D1*rho[self.u]+self.D2*rho[self.v])
        ow=self.OW/rho[self.oi]
        A=self.P.update(add(self.n,self.po,ow),w)
        return A,w,ow
    def cap(self,a):return self.area*np.where(self.solid,8978*381,(1-a)*(L*CL)+a*(V*CV))
