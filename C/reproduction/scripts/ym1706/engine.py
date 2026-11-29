"""ym1706 independent SU(2) Wilson Hessian engine (2x2 complex matrices).

Written from scratch (does not import ym1632/ym1698 code). S = sum_p (1 - tr(U_p)/2),
right exponential charts U_l exp(X_l), X_l = sum_a x_a tau_a, tau = (i s3, i s2, i s1)
(quaternion i,j,k), metric sum x_a^2.  Float only: diagnostics / proposals.
"""
import itertools, numpy as np
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1,-1]).astype(complex)
TAU=[1j*s3,1j*s2,1j*s1]
def expm_su2(X):
    # X anti-Hermitian traceless: X = i v.sigma
    a=np.sqrt(max(np.linalg.det(X).real,0.0))  # det(i v.sigma)=|v|^2
    return np.cos(a)*np.eye(2)+(np.sinc(a/np.pi))*X
class Lattice:
    def __init__(s,L=3,d=4):
        s.L,s.d=L,d; s.sites=list(itertools.product(range(L),repeat=d))
        s.sidx={x:i for i,x in enumerate(s.sites)}; s.nl=len(s.sites)*d
    def li(s,x,m): return s.sidx[x]*s.d+m
    def sh(s,x,m,k=1):
        y=list(x); y[m]=(y[m]+k)%s.L; return tuple(y)
    def plaqs(s):
        for x in s.sites:
            for m in range(s.d):
                for n in range(m+1,s.d):
                    yield [(s.li(x,m),False),(s.li(s.sh(x,m),n),False),(s.li(s.sh(x,n),m),True),(s.li(x,n),True)]
def abelian(lat,theta):
    """theta: array (nl,) of link angles; U=exp(i theta s3)."""
    U=np.zeros((lat.nl,2,2),complex); U[:,0,0]=np.exp(1j*theta); U[:,1,1]=np.exp(-1j*theta); return U
def action(lat,U):
    S=0.0
    for p in lat.plaqs():
        M=np.eye(2)
        for l,inv in p: M=M@(U[l].conj().T if inv else U[l])
        S+=1-M.trace().real/2
    return S
def grad_hess(lat,U):
    n=3*lat.nl; Hm=np.zeros((n,n)); g=np.zeros(n)
    for p in lat.plaqs():
        F=[U[l].conj().T if inv else U[l] for l,inv in p]
        # first derivative factors
        D=[[(-t@F[i]) if p[i][1] else (F[i]@t) for t in TAU] for i in range(4)]
        def word(rep):
            M=np.eye(2)
            for i in range(4): M=M@rep.get(i,F[i])
            return -M.trace().real/2
        for i in range(4):
            li=p[i][0]
            for a in range(3):
                g[3*li+a]+=word({i:D[i][a]})
                # same-link second derivative: (tau_a tau_b + tau_b tau_a)/2 = -delta
                Hm[3*li+a,3*li+a]+=word({i:-F[i]})
            for j in range(i+1,4):
                lj=p[j][0]
                for a in range(3):
                    for b in range(3):
                        v=word({i:D[i][a],j:D[j][b]})
                        Hm[3*li+a,3*lj+b]+=v; Hm[3*lj+b,3*li+a]+=v
    return g,Hm
def gauge_dirs(lat,U):
    """columns: X_l = Ad(U_l^-1) w_x - w_{x+mu} for each site generator."""
    G=np.zeros((3*lat.nl,3*len(lat.sites)))
    for x in lat.sites:
        for m in range(lat.d):
            l=lat.li(x,m); y=lat.sidx[lat.sh(x,m)]; Ul=U[l]
            for a in range(3):
                A=Ul.conj().T@TAU[a]@Ul
                for b in range(3):
                    G[3*l+b,3*lat.sidx[x]+a]+=-np.trace(TAU[b]@A).real/2
                G[3*l+a,3*y+a]-=1
    return G
def flux_theta(lat,h,planes=((0,1),)):
    """boundary-corrected unit flux 2pi/9 per plaquette in each listed plane (a,b):
       theta_b = phi x_a ; theta_a = -3 phi x_b 1[x_a=2]; plus h_mu/3 on every mu-link."""
    phi=2*np.pi/9; th=np.zeros(lat.nl)
    for x in lat.sites:
        for m in range(lat.d):
            t=h[m]/3
            for a,b in planes:
                if m==b: t+=phi*x[a]
                if m==a and x[a]==2: t+=-3*phi*x[b]
            th[lat.li(x,m)]=t
    return th
