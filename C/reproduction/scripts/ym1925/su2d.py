"""ym1925: dimension-general SU(2) Wilson engine with per-plaquette weights.

U has shape (D, L,...,L, 4): quaternion (a0,a1,a2,a3) per link, product = SU(2) product.
Plaquette angle theta_p = arccos(a0(U_p)) = unit-S^3 distance d(U_p, 1) (project convention).
W = sum_p (1 - a0(U_p)).  Tangent vectors are left-invariant: U -> U exp(sum_a X_a e_a).
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np


def qmul(p, q):
    a0, a1, a2, a3 = np.moveaxis(p, -1, 0)
    b0, b1, b2, b3 = np.moveaxis(q, -1, 0)
    return np.stack([a0*b0 - a1*b1 - a2*b2 - a3*b3,
                     a0*b1 + a1*b0 + a2*b3 - a3*b2,
                     a0*b2 - a1*b3 + a2*b0 + a3*b1,
                     a0*b3 + a1*b2 - a2*b1 + a3*b0], axis=-1)


def qconj(q):
    c = q.copy()
    c[..., 1:] *= -1
    return c


def qexp(X):
    n = np.linalg.norm(X, axis=-1)
    s = np.where(n > 1e-300, np.sin(n)/np.where(n > 0, n, 1), 1.0)
    return np.concatenate([np.cos(n)[..., None], X*s[..., None]], axis=-1)


def retract(U, X):
    V = qmul(U, qexp(X))
    return V/np.linalg.norm(V, axis=-1, keepdims=True)


def sh(a, mu, s=1):
    """value at x + s*e_mu (axis mu of the site array)"""
    return np.roll(a, -s, axis=mu)


def pairs(D):
    return [(m, n) for m in range(D) for n in range(m+1, D)]


def plaq(U):
    D = U.shape[0]
    return {(m, n): qmul(qmul(U[m], sh(U[n], m)), qmul(qconj(sh(U[m], n)), qconj(U[n])))
            for (m, n) in pairs(D)}


def angles(U):
    P = plaq(U)
    return {k: np.arccos(np.clip(v[..., 0], -1, 1)) for k, v in P.items()}


def action(U, w=None):
    P = plaq(U)
    if w is None:
        return float(sum((1 - v[..., 0]).sum() for v in P.values()))
    return float(sum((w[k]*(1 - v[..., 0])).sum() for k, v in P.items()))


_E = np.eye(4)[1:]


def grad(U, w=None):
    """left-invariant gradient of sum_p w_p (1 - a0(U_p)); w dict (m,n)->site array or None."""
    D = U.shape[0]
    S = np.zeros_like(U)
    for mu in range(D):
        for nu in range(D):
            if nu == mu:
                continue
            key = (min(mu, nu), max(mu, nu))
            wf = 1.0 if w is None else w[key][..., None]
            f = qmul(sh(U[nu], mu), qmul(qconj(sh(U[mu], nu)), qconj(U[nu])))
            Ub = sh(U[nu], nu, -1)
            b = qmul(qconj(sh(Ub, mu)), qmul(qconj(sh(U[mu], nu, -1)), Ub))
            wb = 1.0 if w is None else sh(w[key], nu, -1)[..., None]
            S[mu] += wf*f + wb*b
    g = np.empty(U.shape[:-1] + (3,))
    for a in range(3):
        Ue = qmul(U, np.broadcast_to(_E[a], U.shape))
        g[..., a] = -(Ue[..., 0]*S[..., 0] - (Ue[..., 1:]*S[..., 1:]).sum(-1))
    return g


def hess_g(U, g, h=1e-5):
    """d/de grad(U exp(e g)) at e=0 = grad of F = |g|^2/2 (bracket term vanishes for X=g)."""
    n = np.sqrt((g*g).sum())
    if n == 0:
        return np.zeros_like(g)
    s = h/n
    return (grad(retract(U, s*g)) - grad(retract(U, -s*g)))/(2*s)


def haar(shape, rng):
    q = rng.standard_normal(shape + (4,))
    return q/np.linalg.norm(q, axis=-1, keepdims=True)


def ident(D, L):
    U = np.zeros((D,) + (L,)*D + (4,))
    U[..., 0] = 1
    return U


def flux(D, L, n=1, plane=(0, 1), axis=3):
    """embedded abelian constant flux 2 pi n/L^2 in plane (m,n) along imaginary unit `axis`."""
    m, k = plane
    U = ident(D, L)
    X = np.indices((L,)*D)
    th1 = 2*np.pi*n*X[k]/L**2                     # U_m = exp(i th1 e)
    th2 = np.where(X[k] == L-1, -2*np.pi*n*X[m]/L, 0.0)  # seam on U_k
    for mu, th in ((m, th1), (k, th2)):
        U[mu][..., 0] = np.cos(th)
        U[mu][..., axis] = np.sin(th)
    return U


def stabiliser_sv(U, k=4):
    """smallest singular values of D0: xi(x) -> xi(x) - Ad(U_mu(x)) xi(x+mu) (left frame).
    A zero singular value means a covariantly constant xi, i.e. U is reducible."""
    D = U.shape[0]
    L = U.shape[1]
    N = L**D
    R = rotations(U)          # (D, sites, 3, 3) Ad(U)
    rows = []
    idx = np.arange(N).reshape((L,)*D)
    M = np.zeros((D*N*3, N*3))
    for mu in range(D):
        nb = sh(idx, mu).ravel()
        Rm = R[mu].reshape(N, 3, 3)
        for s in range(N):
            r = (mu*N + s)*3
            M[r:r+3, 3*s:3*s+3] += np.eye(3)
            M[r:r+3, 3*nb[s]:3*nb[s]+3] -= Rm[s]
    sv = np.linalg.svd(M, compute_uv=False)
    return sv[-k:][::-1]


def rotations(U):
    a0, a1, a2, a3 = np.moveaxis(U, -1, 0)
    R = np.empty(U.shape[:-1] + (3, 3))
    R[..., 0, 0] = a0*a0 + a1*a1 - a2*a2 - a3*a3
    R[..., 0, 1] = 2*(a1*a2 - a0*a3)
    R[..., 0, 2] = 2*(a1*a3 + a0*a2)
    R[..., 1, 0] = 2*(a1*a2 + a0*a3)
    R[..., 1, 1] = a0*a0 - a1*a1 + a2*a2 - a3*a3
    R[..., 1, 2] = 2*(a2*a3 - a0*a1)
    R[..., 2, 0] = 2*(a1*a3 - a0*a2)
    R[..., 2, 1] = 2*(a2*a3 + a0*a1)
    R[..., 2, 2] = a0*a0 - a1*a1 - a2*a2 + a3*a3
    return R
