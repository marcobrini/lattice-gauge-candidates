"""ym1925 certificate: an exact SU(2) Wilson critical point near a float configuration U0.

Method (see ym1925 report, Section 3):
  * U0 := q/|q| for the stored float quaternions q (exact real point; enclosed in mpmath iv).
  * phi(X) = U0 exp(X) (left frame), f = W o phi on R^n, n = 3 D L^D.
  * g = grad f(0) and H = Hess f(0) are enclosed in interval arithmetic (prec bits) from the
    exact insertion formula: for plaquette factor U_i e^{X_i} insert Y after U_i; for a daggered
    factor e^{-X_i} U_i^dagger insert -Y before U_i^dagger; the second-order diagonal block term is
    -<Y_i,Z_i> a0(P).
  * slice T = range(Q), Q float (n x m) with columns ~ orthonormal basis of the complement of the
    gauge tangent range(D0) at U0.  F(y) = Q^T grad f(Q y).
  * Newton-Kantorovich: beta >= ||A^{-1}|| (A = Q^T H Q, via verified inertia: no eigenvalue in
    [-delta, delta]), eta = beta ||Q^T g||, K = 32 e^{4r} ||Q||^3 (d=3) bounds the Lipschitz constant of
    DF on the ball, h = beta K eta <= 1/2 => unique zero y* with |y*| <= 2 eta.
  * transversality: sigma_min([Q, D0]) > 0 at y = 0, perturbation at |X*| = |Q y*| tiny.
Floating-point matrix products use the a priori bound |fl(AB) - AB| <= 2 gamma_n |A||B|.
usage: cert.py U.npy out.json [delta]
"""
import sys, json, time
import numpy as np
import mpmath
from mpmath import iv
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from su2d import grad as fgrad, stabiliser_sv, angles, action, rotations, sh, pairs

iv.prec = 120
U_EPS = 2.0**-53


def gam(n):
    return n*U_EPS/(1 - n*U_EPS)


def ivq(q):
    return [iv.mpf(float(x)) for x in q]


def qm(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return [a0*b0 - a1*b1 - a2*b2 - a3*b3,
            a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1,
            a0*b3 + a1*b2 - a2*b1 + a3*b0]


def qc(a):
    return [a[0], -a[1], -a[2], -a[3]]


UNIT = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


def unit_iv(a, sgn=1):
    return [iv.mpf(sgn*x) for x in UNIT[a]]


def inertia_check(M, E):
    """M float symmetric, exact matrix M_ex with |M_ex - M| <= E elementwise.  Returns
    (ok, neg): ok => M_ex nonsingular and has exactly `neg` negative eigenvalues."""
    m = M.shape[0]
    lam, V = np.linalg.eigh(M)
    aV = np.abs(V)
    MV = M @ V
    C = V.T @ MV
    EC = aV.T @ ((E + U_EPS*np.abs(M)) @ aV) + 2*gam(m)*(aV.T @ (np.abs(M) @ aV)) + 2*gam(m)*(aV.T @ np.abs(MV))
    EC *= (1 + 4*gam(2*m))
    c = np.diag(C)
    rad = np.abs(C).sum(1) - np.abs(c) + EC.sum(1)
    return bool(np.all(np.abs(c) > rad)), int((c < 0).sum()), float(np.min(np.abs(c) - rad))


def main():
    U = np.load(sys.argv[1]); out = sys.argv[2]
    delta = float(sys.argv[3]) if len(sys.argv) > 3 else None
    t0 = time.time()
    D = U.shape[0]; L = U.shape[1]; N = L**D; n = 3*D*N
    assert D == 3, 'K constant below is for d = 3'
    idx = np.arange(N).reshape((L,)*D)
    # exact normalised links, interval enclosure
    links = {}
    for mu in range(D):
        for s in range(N):
            x = np.unravel_index(s, (L,)*D)
            q = ivq(U[(mu,) + x])
            nr = iv.sqrt(q[0]**2 + q[1]**2 + q[2]**2 + q[3]**2)
            links[(mu, s)] = [c/nr for c in q]
    # plaquettes as lists of (link id, dagger flag)
    plist = []
    for (m, k) in pairs(D):
        for s in range(N):
            x = np.array(np.unravel_index(s, (L,)*D))
            xm = x.copy(); xm[m] = (xm[m] + 1) % L
            xk = x.copy(); xk[k] = (xk[k] + 1) % L
            plist.append([((m, s), 0), ((k, int(idx[tuple(xm)])), 0), ((m, int(idx[tuple(xk)])), 1), ((k, s), 1)])
    col = lambda lk, a: 3*(lk[0]*N + lk[1]) + a
    g = [iv.mpf(0) for _ in range(n)]
    Hm = np.zeros((n, n)); Hr = np.zeros((n, n))
    Hiv = {}
    one = [iv.mpf(1), iv.mpf(0), iv.mpf(0), iv.mpf(0)]

    def factor(lk, dag):
        q = links[lk]
        return qc(q) if dag else q

    for P in plist:
        F = [factor(lk, dg) for lk, dg in P]
        # prefix/suffix products
        pre = [one]
        for f in F:
            pre.append(qm(pre[-1], f))
        suf = [one]
        for f in reversed(F):
            suf.append(qm(f, suf[-1]))
        suf = suf[::-1]   # suf[i] = F[i] ... F[3]
        a0P = pre[4][0]

        def ins(i, a):
            # factor i with first-order insertion of unit a
            lk, dg = P[i]
            if dg:
                return qm(unit_iv(a, -1), F[i])
            return qm(F[i], unit_iv(a))
        # gradient: W = sum (1 - a0)  => g = -d a0
        for i in range(4):
            for a in range(3):
                v = qm(qm(pre[i], ins(i, a)), suf[i+1])
                g[col(P[i][0], a)] -= v[0]
        # Hessian: -(d2 a0)
        for i in range(4):
            for j in range(4):
                for a in range(3):
                    for b in range(3):
                        ci = col(P[i][0], a); cj = col(P[j][0], b)
                        if i == j:
                            val = -a0P if a == b else None
                            if val is None:
                                continue
                            val = -val  # H = -(d2 a0); d2 a0 = -<Y,Z> a0P
                        elif i < j:
                            mid = one
                            for k in range(i+1, j):
                                mid = qm(mid, F[k])
                            v = qm(qm(qm(qm(pre[i], ins(i, a)), mid), ins(j, b)), suf[j+1])
                            val = -v[0]
                        else:
                            continue
                        key = (ci, cj)
                        Hiv[key] = Hiv.get(key, iv.mpf(0)) + val
                        if i != j:
                            key2 = (cj, ci)
                            Hiv[key2] = Hiv.get(key2, iv.mpf(0)) + val
    for (i, j), v in Hiv.items():
        lo, hi = float(v.a), float(v.b)
        mid = 0.5*(lo + hi)
        Hm[i, j] = mid
        Hr[i, j] = max(hi - mid, mid - lo) + 2*U_EPS*abs(mid) + 1e-300
    gmid = np.array([float(x.mid) for x in g])
    grad_ub = float(iv.sqrt(sum(x**2 for x in g)).b)
    t1 = time.time()
    # sanity: compare with float engine
    gf = fgrad(U).ravel()
    # gauge tangent D0 at U0 (left frame): infinitesimal gauge xi changes U_mu(x) by
    # U^{-1} xi(x) U - xi(x+mu)  ->  columns as in su2d.stabiliser_sv (up to sign/transpose)
    R = rotations(U / np.linalg.norm(U, axis=-1, keepdims=True))   # Ad(U)
    D0 = np.zeros((n, 3*N))
    for mu in range(D):
        nb = sh(idx, mu).ravel()
        Rm = R[mu].reshape(N, 3, 3)
        for s in range(N):
            r = 3*(mu*N + s)
            D0[r:r+3, 3*s:3*s+3] += Rm[s].T
            D0[r:r+3, 3*nb[s]:3*nb[s]+3] -= np.eye(3)
    # check gauge directions are null for f to first order: g . D0 ~ 0 and H D0 ~ small
    gauge_g = float(np.abs(gf @ D0).max())
    # validation of D0 (gauge tangent) and of the interval Hessian against the float engine
    from polish import hessian as fd_hessian
    from su2d import retract, qmul, qconj, qexp
    Hfd = fd_hessian(U)
    hess_vs_fd = float(np.abs(Hm - Hfd).max())
    HD0 = float(np.abs(Hm @ D0).max())
    rng = np.random.default_rng(5)
    xi = rng.standard_normal((N, 3))*1e-6
    hx = qexp(xi.reshape((L,)*D + (3,)))
    Un = U / np.linalg.norm(U, axis=-1, keepdims=True)
    Ug = np.stack([qmul(qmul(hx, Un[mu]), qconj(sh(hx, mu))) for mu in range(D)])
    Xg = np.stack([2*qmul(qconj(Un[mu]), Ug[mu])[..., 1:] for mu in range(D)])  # ~ log for small
    Xg = np.stack([qmul(qconj(Un[mu]), Ug[mu])[..., 1:] for mu in range(D)])
    gauge_tangent_err = float(np.abs(Xg.ravel() - D0 @ xi.ravel()).max()/np.abs(D0 @ xi.ravel()).max())
    Uq, sv, Vt = np.linalg.svd(D0, full_matrices=True)
    rk = int((sv > 1e-8*sv[0]).sum())
    Q = Uq[:, rk:]             # complement of range(D0)
    m = Q.shape[1]
    aQ = np.abs(Q)
    # A = Q^T H Q with error bound
    HQ = Hm @ Q
    A = Q.T @ HQ
    E = aQ.T @ (Hr @ aQ) + 2*gam(n)*(aQ.T @ (np.abs(Hm) @ aQ)) + 2*gam(n)*(aQ.T @ np.abs(HQ))
    E = 0.5*(E + E.T) + U_EPS*np.abs(0.5*(A + A.T))
    A = 0.5*(A + A.T)
    E = E*(1 + 4*gam(2*n))
    errA = float(np.sqrt((E**2).sum()))
    lam = np.linalg.eigvalsh(A)
    absmin = float(np.min(np.abs(lam)))
    if delta is None:
        delta = 0.5*absmin
    res = {}
    for sgn in (-1, 1):
        ok, neg, marg = inertia_check(A + sgn*delta*np.eye(m), E)
        res[sgn] = dict(ok=ok, neg=neg, min_margin=marg)
    inertia_ok = res[-1]['ok'] and res[1]['ok'] and res[-1]['neg'] == res[1]['neg']
    # ||Q|| upper bound: Gershgorin on Q^T Q
    G = Q.T @ Q
    EG = 2*gam(n)*(aQ.T @ aQ)
    nQ2 = float(np.max(np.abs(G).sum(1) + EG.sum(1)))
    normQ = np.sqrt(nQ2)*(1 + 1e-15)
    beta = 1.0/delta
    # ||Q^T g|| <= ||Q|| ||g||
    eta = beta*normQ*grad_ub
    r = 2*eta*normQ + 1e-30
    K = 32*np.exp(4*r)*normQ**3
    h = beta*K*eta
    # transversality: sigma_min([Q, D0n]) with D0 column-normalised; Gershgorin lower bound on Gram
    B = np.hstack([Q, D0/np.linalg.norm(D0, axis=0)])
    Gb = B.T @ B
    lmin_float = float(np.linalg.eigvalsh(Gb)[0])
    EGb = 2*gam(n)*(np.abs(B).T @ np.abs(B)) + 1e-14
    tr_ok, tr_neg, _ = inertia_check(Gb - 0.5*lmin_float*np.eye(Gb.shape[0]), EGb)
    G0 = D0.T @ D0
    l0 = float(np.linalg.eigvalsh(G0)[0])
    EG0 = 2*gam(n)*(np.abs(D0).T @ np.abs(D0)) + 1e-14
    irr_ok, irr_neg, _ = inertia_check(G0 - 0.5*l0*np.eye(G0.shape[0]), EG0)
    th = angles(U / np.linalg.norm(U, axis=-1, keepdims=True))
    maxang = float(max(v.max() for v in th.values()))
    # rigorous plaquette-angle bound at U0 from interval a0's, plus movement 4 r
    a0min = 1.0
    for P in plist:
        F = [factor(lk, dg) for lk, dg in P]
        pr = one
        for f in F:
            pr = qm(pr, f)
        a0min = min(a0min, float(pr[0].a))
    maxang_ub = float(mpmath.acos(mpmath.mpf(a0min))) + 1e-14 + 8*r   # acos decreasing; mp 53-bit, +1e-14 slack
    rec = dict(file=sys.argv[1], D=D, L=L, n=n, slice_dim=m, gauge_rank=rk, W=action(U / np.linalg.norm(U, axis=-1, keepdims=True)),
               grad_norm_ub=grad_ub, grad_float_vs_iv=float(np.abs(gf - gmid).max()),
               gauge_grad_float=gauge_g, hess_iv_vs_fd=hess_vs_fd, hess_times_gauge=HD0, gauge_tangent_rel_err=gauge_tangent_err, H_radius_max=float(Hr.max()), errA_frob=errA,
               eig_absmin_float=absmin, index_float=int((lam < 0).sum()), delta=delta, inertia=res,
               inertia_ok=inertia_ok, normQ_ub=normQ, beta=beta, eta=eta, K=K, h=h,
               kantorovich_ok=bool(inertia_ok and h <= 0.5), existence_radius=r,
               transversality_gram_min_float=lmin_float, transversality_ok=bool(tr_ok and tr_neg == 0),
               irreducible_gram_min_float=l0, irreducible_ok=bool(irr_ok and irr_neg == 0), irreducible_stab_sv_float=[float(x) for x in stabiliser_sv(U, 2)],
               maxangle_float=maxang, maxangle_ub_certified=maxang_ub,
               radius_2pi_over_L2=2*np.pi/L**2, maxangle_ub_over_radius=maxang_ub/(2*np.pi/L**2),
               seconds_iv=t1-t0, seconds=time.time()-t0)
    print(json.dumps(rec, indent=1))
    json.dump(rec, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
