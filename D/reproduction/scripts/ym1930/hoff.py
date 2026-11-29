"""ym1930: dense off-diagonal Wilson Hessian H_off(U) for 4D SU(2) on an anisotropic torus.
Independent of ym134/ym135/ym1926 code.  Quaternions q=(w,x,y,z); su(2)=pure quaternions,
|X|^2 = -1/2 tr X^2 = Euclidean norm of (x,y,z).  S = -beta sum_p Re P_p (Re = 1/2 tr),
U_l -> U_l exp(x_l).  Returns H (units of beta), 3*nlinks square, link index l = mu*V + site."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import itertools
import numpy as np

def qm(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], -1)

def qc(a):
    return a*np.array([1., -1, -1, -1])

E = np.eye(4)[1:]          # e_1,e_2,e_3 = i,j,k
ONE = np.array([1., 0, 0, 0])

class Torus:
    def __init__(self, shape):
        self.shape = tuple(shape); self.V = int(np.prod(shape)); self.d = len(shape); self.nl = self.d*self.V
        self.coords = np.array(list(itertools.product(*[range(n) for n in shape])))
    def site(self, c):
        c = np.asarray(c) % np.array(self.shape)
        return int(np.ravel_multi_index(tuple(c), self.shape))
    def link(self, c, mu):
        return mu*self.V + self.site(c)
    def plaquettes(self):
        """(links [l1,l2,l3,l4], signs) with P = U1 U2 U3^-1 U4^-1."""
        out = []
        for c in self.coords:
            for mu, nu in itertools.combinations(range(self.d), 2):
                em = np.eye(self.d, dtype=int)[mu]; en = np.eye(self.d, dtype=int)[nu]
                out.append(((self.link(c, mu), self.link(c+em, nu), self.link(c+en, mu), self.link(c, nu)), (mu, nu)))
        return out

SIGNS = (1, 1, -1, -1)

def word(U, links, slot_ins):
    """Product U1 U2 U3^-1 U4^-1 with quaternion slot_ins[k] inserted after U_k (forward)
    or before U_k^-1 (reversed); slot_ins[k] None means nothing."""
    W = ONE.copy()
    for k, l in enumerate(links):
        if SIGNS[k] > 0:
            W = qm(W, U[l])
            if slot_ins[k] is not None: W = qm(W, slot_ins[k])
        else:
            if slot_ins[k] is not None: W = qm(W, slot_ins[k])
            W = qm(W, qc(U[l]))
    return W

def hoff(tor, U):
    n = 3*tor.nl; H = np.zeros((n, n)); planes = []
    for links, pl in tor.plaquettes():
        for a in range(4):
            for b in range(a+1, 4):
                la, lb = links[a], links[b]
                blk = np.zeros((3, 3))
                for i in range(3):
                    for j in range(3):
                        ins = [None]*4; ins[a] = E[i]; ins[b] = E[j]
                        blk[i, j] = -SIGNS[a]*SIGNS[b]*word(U, links, ins)[0]
                H[3*la:3*la+3, 3*lb:3*lb+3] += blk
                H[3*lb:3*lb+3, 3*la:3*la+3] += blk.T
    return H

def plaq_values(tor, U):
    return [(pl, word(U, links, [None]*4)) for links, pl in tor.plaquettes()]

def const_config(tor, g):
    U = np.zeros((tor.nl, 4))
    for mu in range(tor.d): U[mu*tor.V:(mu+1)*tor.V] = g[mu]
    return U

def rand_su2(n, rng):
    q = rng.normal(size=(n, 4)); return q/np.linalg.norm(q, axis=1, keepdims=True)
