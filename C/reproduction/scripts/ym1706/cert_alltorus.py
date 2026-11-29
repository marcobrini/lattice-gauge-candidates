"""ym1706 Theorem D certificate: the whole double-flux torus is Hessian-unstable.

By Lemma P (product trial, see ym1706.md) for every h in R^4
   lambda_min(H4(h)) <= lambda2(h0,h1) + mu(h2,h3),
lambda2 = lowest eigenvalue of the 2D charged Wilson Hessian (flux 2pi/9 per plaquette, 01 plane),
mu = lowest eigenvalue of E (charge-2 covariant Laplacian, 23 plane).
Both are 2pi-periodic in each holonomy (gauge g_x = exp(i 2pi x_mu/3)). We cover [0,2pi]^2 by
boxes; in each box a dyadic trial vector (proposed by floats at the centre) gives an interval
enclosure of the Rayleigh quotient over the whole box (mpmath.iv, holonomy as interval).
Certified: sup lambda2 <= LAM_MAX and sup mu <= MU_MAX with LAM_MAX + MU_MAX < 0.
"""
import sys,json,itertools,time
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv
sys.path.insert(0,'scripts/ym1706')
from engine import Lattice,abelian,flux_theta,grad_hess
from product_trial import H2,Emat
iv.dps=20
Z=iv.mpf(0); O=iv.mpf(1); PHI=2*iv.pi/9
L2=Lattice(3,2); sites=L2.sites
def qm(a,b):
    w,x,y,z=a; W,X,Y,Q=b
    return (w*W-x*X-y*Y-z*Q, w*X+x*W+y*Q-z*Y, w*Y-x*Q+y*W+z*X, w*Q+x*Y-y*X+z*W)
def qinv(a): return (a[0],-a[1],-a[2],-a[3])
def qs(c,a): return tuple(c*t for t in a)
def prod(fs):
    r=(O,Z,Z,Z)
    for f in fs: r=qm(r,f)
    return r
def theta2(y,m,hb):
    t=hb[m]/3
    if m==1: t+=PHI*y[0]
    if m==0 and y[0]==2: t+=-3*PHI*y[1]
    return t
PL=[[(L2.li(x,0),0),(L2.li(L2.sh(x,0),1),0),(L2.li(L2.sh(x,1),0),1),(L2.li(x,1),1)] for x in sites]
def Q2(hb,vi,den):
    U={L2.li(y,m):(iv.cos(theta2(y,m,hb)),iv.sin(theta2(y,m,hb)),Z,Z) for y in sites for m in range(2)}
    X={l:(Z,iv.mpf(vi[3*l])/den,iv.mpf(vi[3*l+1])/den,iv.mpf(vi[3*l+2])/den) for l in U}
    Q=Z
    for p in PL:
        F=[qinv(U[l]) if inv else U[l] for l,inv in p]
        D=[(qs(-1,qm(X[l],qinv(U[l]))) if inv else qm(U[l],X[l])) for l,inv in p]
        S2=[qs(-sum(c*c for c in X[l][1:]),F[i]) for i,(l,inv) in enumerate(p)]
        tot=Z
        for i in range(4):
            f=F.copy(); f[i]=S2[i]; tot+=prod(f)[0]
            for j in range(i+1,4):
                f=F.copy(); f[i]=D[i]; f[j]=D[j]; tot+=2*prod(f)[0]
        Q-=tot
    return Q/(sum(iv.mpf(c)**2 for c in vi)/den**2)
def Eq(hb,br,bi,den):
    E=Z
    for y in sites:
        for nu in range(2):
            i=L2.sidx[y]; j=L2.sidx[L2.sh(y,nu)]; t=2*theta2(y,nu,hb); c=iv.cos(t); s=iv.sin(t)
            # b_i - e^{it} b_j
            re=iv.mpf(br[i])/den-(c*br[j]-s*bi[j])/den; im=iv.mpf(bi[i])/den-(s*br[j]+c*bi[j])/den
            E+=re*re+im*im
    return E/(sum(iv.mpf(a)**2+iv.mpf(b)**2 for a,b in zip(br,bi))/den**2)
CH=np.arange(54)[np.arange(54)%3!=0]
def prop_a(hc,den):
    e,V=np.linalg.eigh(H2(*hc)[np.ix_(CH,CH)]); v=np.zeros(54); v[CH]=V[:,0]; v/=abs(v).max()
    return [int(round(c*den)) for c in v]
def prop_b(hc,den):
    e,V=np.linalg.eigh(Emat(*hc)); b=V[:,0]*np.exp(-1j*np.angle(V[np.argmax(abs(V[:,0])),0])); b/=abs(b).max()
    return [int(round(c.real*den)) for c in b],[int(round(c.imag*den)) for c in b]
def run(N,den=4096):
    """N boxes per coordinate on [0,2pi]; box edges k*2pi/N (exact rational multiples of pi)."""
    worst_l=-1e9; worst_m=-1e9; t=time.time()
    for i,j in itertools.product(range(N),repeat=2):
        lo=[Fr(2*i,N),Fr(2*j,N)]; hi=[Fr(2*i+2,N),Fr(2*j+2,N)]
        hb=[iv.mpf([iv.mpf(a.numerator)/a.denominator*iv.pi.a,iv.mpf(b.numerator)/b.denominator*iv.pi.b]) for a,b in zip(lo,hi)]
        hc=[float((a+b)/2)*np.pi for a,b in zip(lo,hi)]
        r=Q2(hb,prop_a(hc,den),iv.mpf(den)); worst_l=max(worst_l,float(r.b))
        br,bi=prop_b(hc,den); m=Eq(hb,br,bi,iv.mpf(den)); worst_m=max(worst_m,float(m.b))
    return worst_l,worst_m,time.time()-t
if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 24
    wl,wm,tt=run(N)
    out=dict(N=N,box_width='2pi/%d'%N,sup_lambda2_upper=wl,sup_mu_upper=wm,sum=wl+wm,status='PASS' if wl+wm<0 else 'FAIL',seconds=tt,dps=iv.dps)
    print(out); json.dump(out,open(f'verification/ym1706/alltorus_N{N}.json','w'),indent=1)
