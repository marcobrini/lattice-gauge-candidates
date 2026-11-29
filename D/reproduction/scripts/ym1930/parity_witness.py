"""ym1930 Prop E: explicit lambda_max(H_off)=+14 witnesses with explicit eigenvector when at most
two sides are odd.  Directions are relabelled so odd sides come first.
 k=2 odd (L0,L1 odd; L2,L3 even): U0=(-1)^{x2} i, U1=(-1)^{x3} i, U2=U3=1; eps=(e,-e,e,-e), e=(-1)^{x2+x3}
 k=1 odd (L0 odd; rest even):     U0=(-1)^{x1} i, U2=(-1)^{x3},   U1=U3=1; eps=(e,e,-e,-e), e=(-1)^{x1+x2+x3}
 k=0 (all even):                  same as k=1 formula (i still allowed).
Eigenvector x_{v,mu} = eps_mu(v+mu) * j  (a = j constant).  Usage: parity_witness.py L0 L1 L2 L3"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from hoff import *

def build(shape):
    tor = Torus(shape); nodd = sum(n % 2 for n in shape)
    assert all(shape[m] % 2 == 1 for m in range(nodd)) and nodd <= 2
    U = const_config(tor, [ONE]*4); x = np.zeros((tor.nl, 3))
    def eps(c):
        c = np.asarray(c) % np.array(shape)
        if nodd == 2: e = (-1)**(c[2]+c[3]); return np.array([e, -e, e, -e])
        e = (-1)**(c[1]+c[2]+c[3]); return np.array([e, e, -e, -e])
    for s, c in enumerate(tor.coords):
        if nodd == 2:
            U[0*tor.V+s] = (-1)**c[2]*E[0]; U[1*tor.V+s] = (-1)**c[3]*E[0]
        else:
            U[0*tor.V+s] = (-1)**c[1]*E[0]; U[2*tor.V+s] = (-1)**c[3]*ONE
        for mu in range(4):
            x[mu*tor.V+s] = eps(c+np.eye(4, dtype=int)[mu])[mu]*np.array([0., 1, 0])
    return tor, U, x.ravel()

if __name__ == "__main__":
    shape = tuple(int(a) for a in sys.argv[1:5])
    tor, U, x = build(shape)
    pl = {}
    for p, P in plaq_values(tor, U): pl.setdefault(p, set()).add(int(round(P[0])) if np.allclose(P[1:], 0) else 'nc')
    H = hoff(tor, U)
    r = np.linalg.norm(H@x - 14*x)/np.linalg.norm(x)
    ev = np.linalg.eigvalsh(H)
    print(shape, "plaquette signs by plane:", pl)
    print(shape, "explicit x: |Hx-14x|/|x| = %.2e ; lam_max = %.12f (mult %d) lam_min = %.6f" % (r, ev[-1], np.sum(ev > 14-1e-9), ev[0]), flush=True)
