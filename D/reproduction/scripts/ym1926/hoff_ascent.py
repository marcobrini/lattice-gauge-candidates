"""ym1926: sup over SU(2) configurations of ||H_off(x)||/beta on (Z/L)^4 Wilson.
H_off = mixed (link-link) part of the Hessian of S = -beta sum_p Re q(U_p), unit metric
|X|^2 = -1/2 tr X^2, left-trivialised frames.  beta = 1 throughout.
Own engine (independent of ym1915 scripts).  numpy only."""
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

def qmul(p, q):
    w1, x1, y1, z1 = np.moveaxis(p, -1, 0); w2, x2, y2, z2 = np.moveaxis(q, -1, 0)
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2], -1)
def qconj(q): return q*np.array([1., -1, -1, -1])
def pure(v): return np.concatenate([np.zeros(v.shape[:-1]+(1,)), v], -1)
def rot(q):  # rotation matrix of y -> q y qbar
    w, x, y, z = np.moveaxis(q, -1, 0)
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)], -1),
                     np.stack([2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)], -1),
                     np.stack([2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)], -1)], -2)

class Lattice:
    def __init__(self, L, d=4):
        self.L, self.d = L, d
        self.shape = (L,)*d
        self.nl = d*L**d
        idx = np.arange(L**d).reshape(self.shape)
        self.lid = lambda mu, sh: (mu*L**d + np.roll(idx, [-s for s in sh], axis=tuple(range(d)))).ravel()
        self.planes = list(itertools.combinations(range(d), 2))
        # colour classes: direction mu, sum_{nu!=mu} x_nu mod m (m=2 for even L, 3 for L divisible by 3)
        X = np.indices(self.shape); m = 2 if L % 2 == 0 else 3
        assert L % m == 0; self.ncol = d*m
        self.colour = np.zeros(self.nl, int)
        for mu in range(d):
            par = (sum(X[n] for n in range(d) if n != mu) % m).ravel()
            self.colour[mu*L**d:(mu+1)*L**d] = m*mu + par
    def plaq_links(self, mu, nu):
        e = [0]*self.d; f = [0]*self.d; e[mu] = 1; f[nu] = 1
        return (self.lid(mu, [0]*self.d), self.lid(nu, e), self.lid(mu, f), self.lid(nu, [0]*self.d))

SIGNS = np.array([1., 1., -1., -1.])

def hoff_dense(lat, U):
    """Dense H_off (3 nl x 3 nl) from the transported formula, beta=1."""
    n = 3*lat.nl; H = np.zeros((n, n))
    for mu, nu in lat.planes:
        a, b, c, dd = lat.plaq_links(mu, nu)
        A, B, C, D = U[a], U[b], U[c], U[dd]
        AB = qmul(A, B); ABC = qmul(AB, qconj(C)); W = qmul(ABC, qconj(D))
        R = [rot(A), rot(AB), rot(AB), rot(ABC)]
        w0 = W[:, 0]; u = W[:, 1:]
        ux = np.zeros((len(w0), 3, 3))
        ux[:, 0, 1] = -u[:, 2]; ux[:, 0, 2] = u[:, 1]; ux[:, 1, 0] = u[:, 2]
        ux[:, 1, 2] = -u[:, 0]; ux[:, 2, 0] = -u[:, 1]; ux[:, 2, 1] = u[:, 0]
        K = w0[:, None, None]*np.eye(3) - ux
        ids = [a, b, c, dd]
        for i in range(4):
            for j in range(i+1, 4):
                blk = SIGNS[i]*SIGNS[j]*np.einsum('pki,pkl,plj->pij', R[i], K, R[j])
                for t in range(len(w0)):
                    I, J = 3*ids[i][t], 3*ids[j][t]
                    H[I:I+3, J:J+3] += blk[t]; H[J:J+3, I:I+3] += blk[t].T
    return H

def G_word(lat, U, xi, per_plaquette=False):
    """xi^T H_off xi via the word form 2 sum_{i<j} s_i s_j Re(word_ij); multilinear in each U_e."""
    out = []
    Xi = pure(xi)
    tot = 0.0
    for mu, nu in lat.planes:
        ids = lat.plaq_links(mu, nu)
        A, B, C, D = [U[k] for k in ids]
        x = [Xi[k] for k in ids]
        Cb, Db = qconj(C), qconj(D)
        # word slots: A [x0] B [x1] [-x2] Cb [-x3] Db
        def word(ins):
            seq = [A] + ins[0] + [B] + ins[1] + ins[2] + [Cb] + ins[3] + [Db]
            r = seq[0]
            for s in seq[1:]: r = qmul(r, s)
            return r[:, 0]
        g = 0.0
        for i in range(4):
            for j in range(i+1, 4):
                ins = [[], [], [], []]
                ins[i] = [x[i]]; ins[j] = [x[j]]
                g = g - 2*SIGNS[i]*SIGNS[j]*word(ins)
        out.append((ids, g)); tot += g.sum()
    return (tot, out) if per_plaquette else tot

def top_eig(H, sign):
    w, V = np.linalg.eigh(H)
    return (w[-1], V[:, -1]) if sign > 0 else (w[0], V[:, 0])

def ascent(lat, U, sign=1, iters=60, tol=1e-10, verbose=False):
    lam_old = None
    for it in range(iters):
        H = hoff_dense(lat, U); lam, v = top_eig(H, sign)
        xi = v.reshape(lat.nl, 3)
        if lam_old is not None and abs(lam - lam_old) < tol: break
        lam_old = lam
        for col in range(lat.ncol):
            members = np.where(lat.colour == col)[0]
            g = np.zeros((lat.nl, 4))
            for k in range(4):
                Ut = U.copy(); Ut[members] = np.eye(4)[k]
                _, per = G_word(lat, Ut, xi, True)
                for ids, gp in per:
                    for slot in ids:
                        m = lat.colour[slot] == col
                        np.add.at(g[:, k], slot[m], gp[m])
            gm = sign*g[members]; nrm = np.linalg.norm(gm, axis=1)
            ok = nrm > 1e-14
            U[members[ok]] = gm[ok]/nrm[ok, None]
        if verbose: print(it, lam, flush=True)
    return lam, U

def rand_su2(n, rng):
    q = rng.normal(size=(n, 4)); return q/np.linalg.norm(q, axis=1, keepdims=True)

if __name__ == "__main__":
    L = int(sys.argv[1]); starts = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    lat = Lattice(L); rng = np.random.default_rng(seed)
    # self-tests
    U = rand_su2(lat.nl, rng); H = hoff_dense(lat, U)
    xi = rng.normal(size=(lat.nl, 3))
    print("selftest word vs dense:", G_word(lat, U, xi) - xi.ravel()@H@xi.ravel())
    U1 = np.tile([1., 0, 0, 0], (lat.nl, 1)); w = np.linalg.eigvalsh(hoff_dense(lat, U1))
    print("x=1 spectrum ends:", w[0], w[-1])
    best = {1: -1, -1: -1}
    for s in range(starts):
        for sign in (1, -1):
            lam, Uf = ascent(lat, rand_su2(lat.nl, rng), sign)
            best[sign] = max(best[sign], sign*lam)
            print(f"start {s} sign {sign:+d}: {sign*lam:.6f}", flush=True)
    print("BEST", best)
