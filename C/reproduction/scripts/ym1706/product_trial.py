"""ym1706: product-trial reduction of the double-flux charged Hessian (float check).
z_mu(x) = a_mu(x0,x1) b(x2,x3) for mu in {0,1}, z_2=z_3=0. Claim (Lemma P):
Q4(z) = Q2(a) |b|^2 + |a|^2 E(b), Q2 = 2D charged Wilson Hessian in the 01 plane at (h0,h1),
E(b) = sum_{y,nu} |b(y) - e^{2 i theta_nu(y)} b(y+nu)|^2 (charge-2 covariant Laplacian of the 23 plane)."""
import sys,itertools,numpy as np
sys.path.insert(0,'scripts/ym1706'); from engine import *
L4=Lattice(3,4); L2=Lattice(3,2)
def charged(lat,H):
    idx=np.arange(3*lat.nl); return idx[idx%3!=0]
def H2(h0,h1):
    U=abelian(L2,flux_theta(L2,(h0,h1),((0,1),))); _,H=grad_hess(L2,U); return H
def Emat(h2,h3,sign=+1):
    th=flux_theta(L2,(h2,h3),((0,1),)); n=9; M=np.zeros((n,n),complex)
    for y in L2.sites:
        for nu in range(2):
            i=L2.sidx[y]; j=L2.sidx[L2.sh(y,nu)]; ph=np.exp(sign*2j*th[L2.li(y,nu)])
            # |b_i - ph b_j|^2
            M[i,i]+=1; M[j,j]+=1; M[i,j]-=ph; M[j,i]-=np.conj(ph)
    return M
if __name__=='__main__':
    rng=np.random.default_rng(7)
    h=rng.uniform(0,2*np.pi,4)
    U=abelian(L4,flux_theta(L4,h,((0,1),(2,3)))); _,H4=grad_hess(L4,U)
    A=H2(h[0],h[1])
    for sign in (+1,-1):
      E=Emat(h[2],h[3],sign)
      errs=[]
      for trial in range(3):
        a=rng.normal(size=3*L2.nl); a[0::3]=0      # charged only in 2D (tau index 1,2)
        b=rng.normal(size=9)+1j*rng.normal(size=9)
        # complex charge coordinate per link: w = x_j + i x_k ; product z = w_a * b
        wa=a[1::3]+1j*a[2::3]
        z=np.zeros(3*L4.nl)
        for x in L4.sites:
            for m in range(2):
                w=wa[L2.li((x[0],x[1]),m)]*b[L2.sidx[(x[2],x[3])]]
                l=L4.li(x,m); z[3*l+1]=w.real; z[3*l+2]=w.imag
        lhs=z@H4@z; rhs=(a@A@a)*np.vdot(b,b).real+(a@a)*np.vdot(b,E@b).real
        errs.append(lhs-rhs)
      print('sign',sign,'errors',errs)
