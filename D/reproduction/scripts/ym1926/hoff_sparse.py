"""ym1926: sparse block version of hoff_ascent for L=4 (and L=6).  Same maths, vectorised.
Usage: hoff_sparse.py L starts seed [init]   init in {rand, flux, near_flux, one}"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from hoff_ascent import Lattice, qmul, qconj, rot, rand_su2, SIGNS, G_word

def blocks(lat, U):
    R_, C_, B_ = [], [], []
    for mu, nu in lat.planes:
        a, b, c, dd = lat.plaq_links(mu, nu)
        A, B, C, D = U[a], U[b], U[c], U[dd]
        AB = qmul(A, B); ABC = qmul(AB, qconj(C)); W = qmul(ABC, qconj(D))
        Rm = [rot(A), rot(AB), rot(AB), rot(ABC)]
        w0 = W[:, 0]; u = W[:, 1:]; n = len(w0)
        ux = np.zeros((n, 3, 3))
        ux[:, 0, 1] = -u[:, 2]; ux[:, 0, 2] = u[:, 1]; ux[:, 1, 0] = u[:, 2]
        ux[:, 1, 2] = -u[:, 0]; ux[:, 2, 0] = -u[:, 1]; ux[:, 2, 1] = u[:, 0]
        K = w0[:, None, None]*np.eye(3) - ux
        ids = [a, b, c, dd]
        for i in range(4):
            for j in range(i+1, 4):
                blk = SIGNS[i]*SIGNS[j]*np.einsum('pki,pkl,plj->pij', Rm[i], K, Rm[j])
                R_ += [ids[i], ids[j]]; C_ += [ids[j], ids[i]]; B_ += [blk, np.transpose(blk, (0, 2, 1))]
    return np.concatenate(R_), np.concatenate(C_), np.concatenate(B_)

def matvec(Bk, x):
    R, C, B = Bk; X = x.reshape(-1, 3)
    out = np.zeros_like(X); np.add.at(out, R, np.einsum('pij,pj->pi', B, X[C])); return out.ravel()

def extreme(Bk, n, sign, v0, k=60, rng=None):
    """Lanczos with full reorthogonalisation; returns extreme Ritz pair of sign*H."""
    V = np.zeros((k, n)); v = v0/np.linalg.norm(v0); V[0] = v
    T = np.zeros((k, k))
    for j in range(k):
        w = sign*matvec(Bk, V[j])
        for _ in range(2): w -= V[:j+1].T @ (V[:j+1] @ w)
        T[j, j] = V[j] @ (sign*matvec(Bk, V[j]))
        if j+1 < k:
            nb = np.linalg.norm(w)
            if nb < 1e-12: k = j+1; break
            V[j+1] = w/nb; T[j, j+1] = T[j+1, j] = V[j+1] @ (sign*matvec(Bk, V[j]))
    ev, EV = np.linalg.eigh(T[:k, :k]); y = V[:k].T @ EV[:, -1]
    res = np.linalg.norm(sign*matvec(Bk, y) - ev[-1]*y)
    return sign*ev[-1], y, res

def ascent(lat, U, sign, iters=80, tol=1e-9, rng=None):
    n = 3*lat.nl; v = rng.normal(size=n); old = None
    for it in range(iters):
        Bk = blocks(lat, U)
        for _ in range(3):
            lam, v, res = extreme(Bk, n, sign, v + 1e-3*rng.normal(size=n))
            if res < 1e-7: break
        if old is not None and abs(lam-old) < tol: break
        old = lam; xi = v.reshape(lat.nl, 3)
        for col in range(lat.ncol):
            members = np.where(lat.colour == col)[0]; g = np.zeros((lat.nl, 4))
            for kk in range(4):
                Ut = U.copy(); Ut[members] = np.eye(4)[kk]
                _, per = G_word(lat, Ut, xi, True)
                for ids, gp in per:
                    for slot in ids:
                        m = lat.colour[slot] == col
                        np.add.at(g[:, kk], slot[m], gp[m])
            gm = sign*g[members]; nr = np.linalg.norm(gm, axis=1); ok = nr > 1e-14
            U[members[ok]] = gm[ok]/nr[ok, None]
    return lam, res, it, U

def flux(lat):
    X = np.indices(lat.shape); U = np.tile([1., 0, 0, 0], (lat.nl, 1)); N = lat.L**4
    U[2*N:3*N, 0] = ((-1.)**X[0]).ravel(); U[3*N:4*N, 0] = ((-1.)**X[1]).ravel(); return U

if __name__ == "__main__":
    L, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    init = sys.argv[4] if len(sys.argv) > 4 else "rand"
    lat = Lattice(L); rng = np.random.default_rng(seed)
    best = {1: -99., -1: -99.}
    for s in range(starts):
        for sign in (1, -1):
            if init == "rand": U = rand_su2(lat.nl, rng)
            elif init == "one": U = np.tile([1., 0, 0, 0], (lat.nl, 1))
            else:
                U = flux(lat)
                if init == "near_flux":
                    e = 0.3*rng.normal(size=(lat.nl, 3)); P = np.concatenate([np.ones((lat.nl, 1)), e], 1)
                    P /= np.linalg.norm(P, axis=1, keepdims=True); U = qmul(U, P)
            lam, res, it, U = ascent(lat, U, sign, rng=rng)
            best[sign] = max(best[sign], sign*lam)
            print(f"L={L} {init} start {s} sign {sign:+d}: |lam|={sign*lam:.8f} res={res:.1e} iters={it}", flush=True)
            np.save(f"verification/ym1926/U_L{L}_{init}_s{seed}_{s}_{'p' if sign>0 else 'm'}.npy", U)
    print("BEST", best)
