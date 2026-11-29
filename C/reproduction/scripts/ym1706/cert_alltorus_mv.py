"""ym1706 Theorem D certificate, mean-value form (see cert_alltorus.py for statement).
For each box B with centre c and fixed dyadic trial, R(h) = Q(h)/|v|^2 satisfies
R(h) <= R(c) + sum_mu sup_B |dR/dh_mu| * halfwidth_mu, with R(c) enclosed at the exact centre
and the gradient enclosed over B by forward-mode interval dual numbers. All interval (mpmath.iv)."""
import sys,json,itertools,time
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv
sys.path.insert(0,'scripts/ym1706')
from engine import Lattice
import cert_alltorus as C
iv.dps=20
Z=iv.mpf(0); O=iv.mpf(1); PHI=2*iv.pi/9; L2=C.L2; sites=L2.sites
class Dn:
    __slots__=('v','g')
    def __init__(s,v,g=(Z,Z)): s.v=v; s.g=g
    def __add__(s,o):
        o=o if isinstance(o,Dn) else Dn(o); return Dn(s.v+o.v,(s.g[0]+o.g[0],s.g[1]+o.g[1]))
    __radd__=__add__
    def __neg__(s): return Dn(-s.v,(-s.g[0],-s.g[1]))
    def __sub__(s,o): return s+(-(o if isinstance(o,Dn) else Dn(o)))
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o):
        if not isinstance(o,Dn): return Dn(s.v*o,(s.g[0]*o,s.g[1]*o))
        return Dn(s.v*o.v,(s.g[0]*o.v+s.v*o.g[0],s.g[1]*o.v+s.v*o.g[1]))
    __rmul__=__mul__
def qm(a,b):
    w,x,y,z=a; W,X,Y,Q=b
    return (w*W-x*X-y*Y-z*Q, w*X+x*W+y*Q-z*Y, w*Y-x*Q+y*W+z*X, w*Q+x*Y-y*X+z*W)
def qinv(a): return (a[0],-a[1],-a[2],-a[3])
def qs(c,a): return tuple(t*c for t in a)
def prod(fs):
    r=fs[0]
    for f in fs[1:]: r=qm(r,f)
    return r
def link(y,m,hb):
    t=hb[m]/3
    if m==1: t+=PHI*y[0]
    if m==0 and y[0]==2: t+=-3*PHI*y[1]
    c=iv.cos(t); s=iv.sin(t); g=[Z,Z]; gs=[Z,Z]; g[m]=-s/3; gs[m]=c/3
    return (Dn(c,tuple(g)),Dn(s,tuple(gs)),Dn(Z),Dn(Z))
def Qdual(hb,vi,den):
    U={L2.li(y,m):link(y,m,hb) for y in sites for m in range(2)}
    X={l:tuple(Dn(c) for c in (Z,iv.mpf(vi[3*l])/den,iv.mpf(vi[3*l+1])/den,iv.mpf(vi[3*l+2])/den)) for l in U}
    Q=Dn(Z)
    for p in C.PL:
        F=[qinv(U[l]) if inv else U[l] for l,inv in p]
        D=[(qs(-1,qm(X[l],qinv(U[l]))) if inv else qm(U[l],X[l])) for l,inv in p]
        S2=[qs(-(X[l][1].v**2+X[l][2].v**2+X[l][3].v**2),F[i]) for i,(l,inv) in enumerate(p)]
        for i in range(4):
            f=F.copy(); f[i]=S2[i]; Q=Q-prod(f)[0]
            for j in range(i+1,4):
                f=F.copy(); f[i]=D[i]; f[j]=D[j]; Q=Q-2*prod(f)[0]
    return Q,sum(iv.mpf(c)**2 for c in vi)/den**2
def Edual(hb,br,bi,den):
    E=Dn(Z)
    for y in sites:
        for nu in range(2):
            i=L2.sidx[y]; j=L2.sidx[L2.sh(y,nu)]
            t=2*C.theta2(y,nu,hb); g=[Z,Z]; g[nu]=iv.mpf(2)/3
            c=Dn(iv.cos(t),tuple(-iv.sin(t)*a for a in g)); s=Dn(iv.sin(t),tuple(iv.cos(t)*a for a in g))
            Br=iv.mpf(br[j])/den; Bi=iv.mpf(bi[j])/den
            re=(c*(-Br)+s*Bi)+iv.mpf(br[i])/den; im=(s*(-Br)+c*(-Bi))+iv.mpf(bi[i])/den
            E=E+re*re+im*im
    return E,sum(iv.mpf(a)**2+iv.mpf(b)**2 for a,b in zip(br,bi))/den**2
def ub(fun,lo,hi,args):
    pi=iv.pi
    c=[(iv.mpf(a.numerator)/a.denominator+iv.mpf(b.numerator)/b.denominator)/2*pi for a,b in zip(lo,hi)]
    hw=[(iv.mpf(b.numerator)/b.denominator-iv.mpf(a.numerator)/a.denominator)/2*pi for a,b in zip(lo,hi)]
    box=[iv.mpf([(cc-w).a,(cc+w).b]) for cc,w in zip(c,hw)]
    Qc,n=fun(c,*args); Qb,_=fun(box,*args)  # centre (thin) and whole box
    up=Qc.v+sum(iv.mpf([-1,1])*abs(g)*w for g,w in zip(Qb.g,hw))   # |g| enclosure times halfwidth
    return (up/n).b
def run(N,den=4096,thr_l=None,thr_m=None):
    wl=None; wm=None; t=time.time()
    for i,j in itertools.product(range(N),repeat=2):
        lo=[Fr(2*i,N),Fr(2*j,N)]; hi=[Fr(2*i+2,N),Fr(2*j+2,N)]
        hc=[float((a+b)/2)*np.pi for a,b in zip(lo,hi)]
        l=ub(Qdual,lo,hi,(C.prop_a(hc,den),iv.mpf(den))); br,bi=C.prop_b(hc,den); m=ub(Edual,lo,hi,(br,bi,den))
        wl=l if wl is None or l>wl else wl; wm=m if wm is None or m>wm else wm
    return wl,wm,time.time()-t
if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 24
    wl,wm,tt=run(N)
    tot=wl+wm
    out=dict(N=N,box_width='2pi/%d'%N,sup_lambda2_upper=str(wl),sup_mu_upper=str(wm),sum_upper=str(tot),
             status='PASS' if tot<0 else 'FAIL',seconds=tt,dps=iv.dps,
             scope='every h in [0,2pi]^4 (hence R^4 by 2pi gauge periodicity): lambda_min(H4(h)) <= sum_upper')
    print(out); json.dump(out,open(f'verification/ym1706/alltorus_mv_N{N}.json','w'),indent=1)
