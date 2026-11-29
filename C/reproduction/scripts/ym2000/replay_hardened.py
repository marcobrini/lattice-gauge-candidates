"""Hardened outward-rounded certificate verifier for Paper C (Theorem 3 / Appendix B).

Preserves scripts/ym1925/cert.py untouched (maintaining PINNED_SHA256SUMS integrity)
while closing the final floating-point rounding gaps in cert.py:
  1. Final Gershgorin off-diagonal row sums zero the diagonal BEFORE summation and
     accumulate off-diagonal magnitudes and error bounds with binary64 math.fsum
     followed by outward rounding (np.nextafter(..., +inf)), preventing binary64
     diagonal-subtraction cancellation (e.g., diag=1, offdiag=2^-55).
  2. Interval-to-binary64 conversions for H, g, D0, and B = [Q, D0/sqrt(6)] and
     gam_up(n) use exact rational (fractions.Fraction) outward rounding rather than
     nearest rounding or ad-hoc slacks.
  3. ||Q||_2^2 and ||g||_2 upper bounds and scalar Kantorovich bounds use outward
     rounding / 120-bit interval arithmetic.
  4. Emits explicit shifts, certified outward margins, matrix_inertia_neg, top-level
     certificate_ok, and certified_critical_point_index (null unless certificate_ok)
     for BOTH shifted projected Hessian tests (A - delta*I, A + delta*I) and BOTH
     positive Gram tests (normalized joint Gram B^T B and gauge Gram D0^T D0).
  5. Sets maxangle_ub_certified to null unless certificate_ok holds.

Usage (from C/reproduction/):
  python3 scripts/ym2000/replay_hardened.py --self-test
  python3 scripts/ym2000/replay_hardened.py [--require-cert] U.npy out.json [delta]
"""

import itertools
import json
import math
import operator
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import mpmath
from mpmath import iv
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
YM1925_DIR = SCRIPT_DIR.parent / "ym1925"
sys.path.insert(0, str(YM1925_DIR))
from su2d import action, angles, pairs  # noqa: E402

iv.prec = 120
U_EPS = 2.0 ** -53
TINY = 1e-300


def up(x):
    """Return a binary64 float strictly >= x (one ULP upward if finite)."""
    fx = float(x)
    if not math.isfinite(fx):
        return fx
    return float(np.nextafter(fx, np.inf))


def down(x):
    """Return a binary64 float strictly <= x (one ULP downward if finite)."""
    fx = float(x)
    if not math.isfinite(fx):
        return fx
    return float(np.nextafter(fx, -np.inf))


def iv_lo_f64(v):
    """Guaranteed binary64 lower bound <= v.a."""
    x = float(v.a)
    while iv.mpf(x) > v.a:
        x = down(x)
    return x


def iv_hi_f64(v):
    """Guaranteed binary64 upper bound >= v.b."""
    x = float(v.b)
    while iv.mpf(x) < v.b:
        x = up(x)
    return x


def fraction_up_f64(value):
    """Round an exact rational in the finite binary64 range upward."""
    nearest = float(value)
    if Fraction.from_float(nearest) < value:
        return up(nearest)
    return nearest


def gam_up(n):
    """Guaranteed binary64 upper bound on gamma_n = n*u / (1 - n*u)."""
    n = operator.index(n)
    scale = U_EPS.as_integer_ratio()[1]
    if not 0 <= n < scale:
        raise ValueError("gamma_n requires 0 <= n < 1/u")
    return fraction_up_f64(Fraction(n, scale - n))


def require(cond, msg):
    """Runtime check active even under python3 -O."""
    if not cond:
        raise ValueError(msg)


def matmul_nonneg_ub(A, B):
    """Guaranteed entrywise upper bound on A @ B for nonnegative binary64 A, B."""
    k = A.shape[1]
    require(bool(np.all(A >= 0) and np.all(B >= 0)), "matmul_nonneg_ub requires nonnegative entries")
    # Using |fl(A@B) - A@B| <= gamma_k (A@B) => A@B <= fl(A@B) / (1 - gamma_k)
    # <= fl(A@B) * (1 + 2*gamma_k) + TINY for k*u << 1/2.
    g = gam_up(2 * k)
    factor = up(1.0 + up(2.0 * g))
    prod = A @ B
    return np.nextafter(prod * factor + TINY, np.inf)


def matmul_err_ub(X, EX, Y, EY):
    """Guaranteed entrywise upper bound on |fl(X@Y) - X_ex @ Y_ex| where
    |X_ex - X| <= EX and |Y_ex - Y| <= EY.
    """
    k = X.shape[1]
    aX = np.abs(X)
    aY = np.abs(Y)
    g = gam_up(2 * k)
    t1 = np.nextafter(up(2.0 * g) * matmul_nonneg_ub(aX, aY), np.inf)
    t2 = matmul_nonneg_ub(aX, EY)
    t3 = matmul_nonneg_ub(EX, aY)
    t4 = matmul_nonneg_ub(EX, EY)
    # Sum four nonnegative terms outward (3 additions => 3 ULPs).
    s = np.nextafter(t1 + t2, np.inf)
    s = np.nextafter(s + t3, np.inf)
    s = np.nextafter(s + t4, np.inf)
    return s


def sym_err_ub(E_raw, M_sym):
    """Outward-rounded entrywise error bound for M_sym = fl(0.5 * (M_raw + M_raw^T))."""
    half_sum = np.nextafter(0.5 * np.nextafter(E_raw + E_raw.T, np.inf), np.inf)
    round_term = np.nextafter(up(U_EPS) * np.abs(M_sym), np.inf)
    return np.nextafter(np.nextafter(half_sum + round_term, np.inf) + TINY, np.inf)


def outward_gershgorin_radii(C, EC):
    """Outward-rounded Gershgorin radii for exact matrix C_ex with |C_ex - C| <= EC.

    Zeroes the diagonal of |C| BEFORE summing off-diagonal magnitudes and error
    entries via math.fsum followed by np.nextafter(..., +inf) under the
    binary64 rounding model.
    """
    m = C.shape[0]
    off = np.abs(C)
    np.fill_diagonal(off, 0.0)
    rads = np.empty(m, dtype=np.float64)
    for i in range(m):
        total = math.fsum(itertools.chain(off[i].tolist(), EC[i].tolist()))
        rads[i] = up(total)
    return rads


def outward_row_abs_sum_ub(G, EG):
    """Outward-rounded upper bound on max_i sum_j (|G_ij| + EG_ij)."""
    m = G.shape[0]
    aG = np.abs(G)
    ub = np.empty(m, dtype=np.float64)
    for i in range(m):
        total = math.fsum(itertools.chain(aG[i].tolist(), EG[i].tolist()))
        ub[i] = up(total)
    return ub


def outward_inertia_check(M, E):
    """Certified inertia check for exact symmetric M_ex with |M_ex - M| <= E.

    Uses floating-point eigenvectors V purely as a finite binary64 congruence
    proposal; encloses C_ex = V^T M_ex V around C = fl(V^T fl(M V)) with outward
    error bounds and zero-diagonal outward Gershgorin radii.

    Returns (ok, neg, min_margin_lb).
    """
    m = M.shape[0]
    _, V = np.linalg.eigh(M)
    zeros_V = np.zeros_like(V)

    MV = M @ V
    E_MV = matmul_err_ub(M, E, V, zeros_V)
    C = V.T @ MV
    EC = matmul_err_ub(V.T, zeros_V.T, MV, E_MV)

    c = np.diag(C)
    rads = outward_gershgorin_radii(C, EC)
    margins = np.array([down(abs(float(c[i])) - float(rads[i])) for i in range(m)])
    min_margin_lb = float(np.min(margins))
    ok = bool(np.all(margins > 0.0))
    neg = int((c < 0.0).sum())
    return ok, neg, min_margin_lb


def run_self_test():
    """Check exact rounding regressions and the diagonal cancellation control (active under -O)."""
    require(gam_up(0) == 0.0, f"gam_up(0) should be 0.0, got {gam_up(0)}")
    for bad_n in (-1, 2 ** 53):
        try:
            gam_up(bad_n)
        except ValueError:
            pass
        else:
            require(False, f"gam_up({bad_n}) failed to raise ValueError")
    for n in (2, 4, 162, 324, 384, 486, 768, 1152):
        g_val = gam_up(n)
        require(
            Fraction.from_float(g_val) >= Fraction(n, 2 ** 53 - n),
            f"gam_up({n})={g_val!r} fell below exact n/(2^53-n)",
        )

    eps = 2.0 ** -55
    for lo_t, hi_t in ((-eps, 1.0), (-1.0, eps)):
        mid, radius = iv_to_center_rad(iv.mpf([lo_t, hi_t]))
        exact_mid = Fraction.from_float(mid)
        exact_radius = Fraction.from_float(radius)
        require(
            exact_mid - exact_radius <= Fraction.from_float(lo_t),
            f"lower enclosure failed for [{lo_t}, {hi_t}]",
        )
        require(
            exact_mid + exact_radius >= Fraction.from_float(hi_t),
            f"upper enclosure failed for [{lo_t}, {hi_t}]",
        )
    mid_demo, rad_demo = iv_to_center_rad(iv.mpf([-eps, 1.0]))
    print(
        f"SELF-TEST PASS (__debug__={__debug__}): exact gamma bounds (n in 2,4,162,324,384,486,768,1152) "
        f"and center/radius for [-2^-55, 1] ({mid_demo.hex()}, {rad_demo.hex()})."
    )

    C = np.array([[1.0, eps], [eps, 1.0]], dtype=np.float64)
    EC = np.zeros((2, 2), dtype=np.float64)

    naive = np.abs(C).sum(1) - np.abs(np.diag(C)) + EC.sum(1)
    require(naive[0] == 0.0 and naive[1] == 0.0, f"Expected naive cancellation to 0, got {naive}")

    rads = outward_gershgorin_radii(C, EC)
    require(rads[0] >= eps and rads[1] >= eps, f"Outward radius missed 2^-55: {rads}")

    # Verify a singular matrix [[1, 2^-55], [2^-55, 2^-110]] is NOT falsely certified nonsingular.
    M_sing = np.array([[1.0, eps], [eps, eps * eps]], dtype=np.float64)
    ok_sing, _, marg_sing = outward_inertia_check(M_sing, np.zeros((2, 2)))
    require(not ok_sing, f"Singular matrix falsely passed: margin={marg_sing}")

    # Verify strictly positive definite diag(1, 2^-40) passes cleanly.
    M_pd = np.array([[1.0, eps], [eps, 2.0 ** -40]], dtype=np.float64)
    ok_pd, neg_pd, marg_pd = outward_inertia_check(M_pd, np.zeros((2, 2)))
    require(ok_pd and neg_pd == 0 and marg_pd > 0.0, f"PD test failed: {(ok_pd, neg_pd, marg_pd)}")

    print(
        f"SELF-TEST PASS (__debug__={__debug__}): naive sum-diag={naive[0]!r}, outward radius={rads[0]:.3e} (>= 2^-55={eps:.3e}); "
        f"singular rejected (margin={marg_sing:.3e}); PD accepted (margin={marg_pd:.3e})."
    )


def ivq(q):
    return [iv.mpf(float(x)) for x in q]


def qm(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return [
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    ]


def qc(a):
    return [a[0], -a[1], -a[2], -a[3]]


UNIT = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


def unit_iv(a, sgn=1):
    return [iv.mpf(sgn * x) for x in UNIT[a]]


def ad_matrix_iv(q):
    """3x3 interval matrix Ad(q) for unit quaternion q = (w, x, y, z)."""
    w, x, y, z = q
    two = iv.mpf(2)
    one = iv.mpf(1)
    return [
        [one - two * (y * y + z * z), two * (x * y - w * z), two * (x * z + w * y)],
        [two * (x * y + w * z), one - two * (x * x + z * z), two * (y * z - w * x)],
        [two * (x * z - w * y), two * (y * z + w * x), one - two * (x * x + y * y)],
    ]


def iv_to_center_rad(val):
    """Return (mid, rad) in binary64 such that |x - mid| <= rad for all x in val."""
    lo = iv_lo_f64(val)
    hi = iv_hi_f64(val)
    if not (math.isfinite(lo) and math.isfinite(hi)):
        raise ValueError("center/radius requires finite binary64 endpoints")
    exact_lo = Fraction.from_float(lo)
    exact_hi = Fraction.from_float(hi)
    mid = float((exact_lo + exact_hi) / 2)
    exact_mid = Fraction.from_float(mid)
    radius = max(exact_mid - exact_lo, exact_hi - exact_mid)
    return mid, fraction_up_f64(radius)


def main():
    args = [a for a in sys.argv[1:] if a != "--require-cert"]
    require_cert = "--require-cert" in sys.argv[1:]

    if len(args) >= 1 and args[0] == "--self-test":
        run_self_test()
        return

    if len(args) < 2:
        print("usage: replay_hardened.py [--require-cert] U.npy out.json [delta] | --self-test", file=sys.stderr)
        sys.exit(2)

    u_path = args[0]
    out = args[1]
    delta = float(args[2]) if len(args) > 2 else 0.0003
    require(math.isfinite(delta) and delta > 0.0, f"delta must be finite and > 0, got {delta}")
    U = np.load(u_path)
    t0 = time.time()

    D = U.shape[0]
    L = U.shape[1]
    N = L ** D
    n = 3 * D * N
    require(D == 3, f"K constant below is for d = 3, got D={D}")
    require(L >= 2, f"Requires L >= 2 for disjoint outgoing/incoming gauge blocks, got L={L}")
    require(U.shape == (D,) + (L,) * D + (4,), f"Unexpected U shape {U.shape}")
    idx = np.arange(N).reshape((L,) * D)

    # 1. Exact normalized unit quaternions in 120-bit interval arithmetic.
    links = {}
    for mu in range(D):
        for s in range(N):
            x = np.unravel_index(s, (L,) * D)
            q = ivq(U[(mu,) + x])
            nr = iv.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
            links[(mu, s)] = [c / nr for c in q]

    # 2. Plaquette list and exact interval insertion for g and H.
    plist = []
    for (m_dir, k_dir) in pairs(D):
        for s in range(N):
            x = np.array(np.unravel_index(s, (L,) * D))
            xm = x.copy()
            xm[m_dir] = (xm[m_dir] + 1) % L
            xk = x.copy()
            xk[k_dir] = (xk[k_dir] + 1) % L
            plist.append(
                [
                    ((m_dir, s), 0),
                    ((k_dir, int(idx[tuple(xm)])), 0),
                    ((m_dir, int(idx[tuple(xk)])), 1),
                    ((k_dir, s), 1),
                ]
            )

    col = lambda lk, a: 3 * (lk[0] * N + lk[1]) + a
    g = [iv.mpf(0) for _ in range(n)]
    Hiv = {}
    one = [iv.mpf(1), iv.mpf(0), iv.mpf(0), iv.mpf(0)]

    def factor(lk, dag):
        q = links[lk]
        return qc(q) if dag else q

    a0min_iv = iv.mpf(1)
    for P in plist:
        F = [factor(lk, dg) for lk, dg in P]
        pre = [one]
        for f in F:
            pre.append(qm(pre[-1], f))
        suf = [one]
        for f in reversed(F):
            suf.append(qm(f, suf[-1]))
        suf = suf[::-1]
        a0P = pre[4][0]
        if a0P.a < a0min_iv.a:
            a0min_iv = a0P

        def ins(i, a):
            _, dg = P[i]
            if dg:
                return qm(unit_iv(a, -1), F[i])
            return qm(F[i], unit_iv(a))

        for i in range(4):
            for a in range(3):
                v = qm(qm(pre[i], ins(i, a)), suf[i + 1])
                g[col(P[i][0], a)] -= v[0]

        for i in range(4):
            for j in range(4):
                for a in range(3):
                    for b in range(3):
                        ci = col(P[i][0], a)
                        cj = col(P[j][0], b)
                        if i == j:
                            if a != b:
                                continue
                            val = a0P
                        elif i < j:
                            mid = one
                            for k in range(i + 1, j):
                                mid = qm(mid, F[k])
                            v = qm(qm(qm(qm(pre[i], ins(i, a)), mid), ins(j, b)), suf[j + 1])
                            val = -v[0]
                        else:
                            continue
                        Hiv[(ci, cj)] = Hiv.get((ci, cj), iv.mpf(0)) + val
                        if i != j:
                            Hiv[(cj, ci)] = Hiv.get((cj, ci), iv.mpf(0)) + val

    Hm = np.zeros((n, n), dtype=np.float64)
    Hr = np.zeros((n, n), dtype=np.float64)
    for (i, j), v in Hiv.items():
        mid, rad = iv_to_center_rad(v)
        Hm[i, j] = mid
        Hr[i, j] = rad

    grad_norm_iv = iv.sqrt(sum(x ** 2 for x in g))
    grad_ub = iv_hi_f64(grad_norm_iv)
    t1 = time.time()

    # 3. Exact 120-bit interval construction of gauge tangent D0 and column-normalized D0 / sqrt(6).
    D0 = np.zeros((n, 3 * N), dtype=np.float64)
    E_D0 = np.zeros((n, 3 * N), dtype=np.float64)
    D0n = np.zeros((n, 3 * N), dtype=np.float64)
    E_D0n = np.zeros((n, 3 * N), dtype=np.float64)
    inv_sqrt6 = iv.mpf(1) / iv.sqrt(iv.mpf(6))

    for mu in range(D):
        nb = np.roll(idx, -1, axis=mu).ravel()
        for s in range(N):
            r = 3 * (mu * N + s)
            ad_q = ad_matrix_iv(links[(mu, s)])
            # Outgoing block: Ad(q)^T at columns 3*s..3*s+2
            for a in range(3):
                for b in range(3):
                    val = ad_q[b][a]
                    mid, rad = iv_to_center_rad(val)
                    D0[r + a, 3 * s + b] = mid
                    E_D0[r + a, 3 * s + b] = rad
                    mid_n, rad_n = iv_to_center_rad(val * inv_sqrt6)
                    D0n[r + a, 3 * s + b] = mid_n
                    E_D0n[r + a, 3 * s + b] = rad_n
            # Incoming block: -I_3 at columns 3*nb[s]..3*nb[s]+2 (disjoint since L >= 2)
            require(int(nb[s]) != s, "Requires L >= 2 for disjoint outgoing/incoming blocks")
            for a in range(3):
                D0[r + a, 3 * int(nb[s]) + a] = -1.0
                E_D0[r + a, 3 * int(nb[s]) + a] = 0.0
                mid_n, rad_n = iv_to_center_rad(-inv_sqrt6)
                D0n[r + a, 3 * int(nb[s]) + a] = mid_n
                E_D0n[r + a, 3 * int(nb[s]) + a] = rad_n

    # 4. Propose finite binary64 slice basis Q via SVD of D0 (treated as an exact binary64 matrix).
    Uq, sv, _ = np.linalg.svd(D0, full_matrices=True)
    rk = int((sv > 1e-8 * sv[0]).sum())
    Q = Uq[:, rk:].copy()
    m = Q.shape[1]
    zeros_Q = np.zeros_like(Q)

    # 5. Projected Hessian A = Q^T H_ex Q with outward entrywise error E_A.
    HQ = Hm @ Q
    E_HQ = matmul_err_ub(Hm, Hr, Q, zeros_Q)
    A_raw = Q.T @ HQ
    E_Araw = matmul_err_ub(Q.T, zeros_Q.T, HQ, E_HQ)
    A = 0.5 * (A_raw + A_raw.T)
    # Symmetrization error: |fl(0.5*(A_raw + A_raw^T)) - 0.5*(A_raw + A_raw^T)| <= u*|A|
    E_A = sym_err_ub(E_Araw, A)

    lam_float = np.linalg.eigvalsh(A)
    absmin_float = float(np.min(np.abs(lam_float)))
    index_float = int((lam_float < 0.0).sum())

    # 6. Outward shifted projected Hessian inertia tests: A - delta*I and A + delta*I.
    hess_tests = {}
    for sgn, key in ((-1, "minus_delta"), (1, "plus_delta")):
        M_shift = A.copy()
        E_shift = E_A.copy()
        for i in range(m):
            val_iv = iv.mpf(float(A[i, i])) + iv.mpf(sgn) * iv.mpf(delta)
            mid_d, rad_d = iv_to_center_rad(val_iv)
            M_shift[i, i] = mid_d
            E_shift[i, i] = up(float(E_A[i, i]) + rad_d)
        ok, neg, marg = outward_inertia_check(M_shift, E_shift)
        hess_tests[key] = dict(shift=float(sgn * delta), ok=ok, neg=neg, min_margin_lb=marg)

    inertia_ok = bool(
        hess_tests["minus_delta"]["ok"]
        and hess_tests["plus_delta"]["ok"]
        and hess_tests["minus_delta"]["neg"] == hess_tests["plus_delta"]["neg"]
    )
    hess_min_margin_lb = min(
        hess_tests["minus_delta"]["min_margin_lb"],
        hess_tests["plus_delta"]["min_margin_lb"],
    )

    # 7. Outward ||Q||_2 upper bound via Gershgorin on Q^T Q.
    G_Q = Q.T @ Q
    E_GQ = matmul_err_ub(Q.T, zeros_Q.T, Q, zeros_Q)
    nQ2_ub = float(np.max(outward_row_abs_sum_ub(G_Q, E_GQ)))
    normQ_ub = iv_hi_f64(iv.sqrt(iv.mpf(nQ2_ub)))

    # 8. Scalar Newton-Kantorovich bounds in 120-bit interval arithmetic.
    delta_iv = iv.mpf(delta)
    beta_iv = iv.mpf(1) / delta_iv
    normQ_iv = iv.mpf(normQ_ub)
    grad_iv = iv.mpf(grad_ub)
    eta_iv = beta_iv * normQ_iv * grad_iv
    r_iv = iv.mpf(2) * eta_iv * normQ_iv
    K_iv = iv.mpf(32) * iv.exp(iv.mpf(4) * r_iv) * (normQ_iv ** 3)
    h_iv = beta_iv * K_iv * eta_iv

    beta_ub = iv_hi_f64(beta_iv)
    eta_ub = iv_hi_f64(eta_iv)
    r_ub = iv_hi_f64(r_iv)
    K_ub = iv_hi_f64(K_iv)
    h_ub = iv_hi_f64(h_iv)
    kantorovich_ok = bool(inertia_ok and (h_iv.b <= iv.mpf("0.5").a))

    # Fixed-radius contraction constants matching Paper C Section 6 (R = 1e-10).
    R_fixed = iv.mpf("1e-10")
    r_fixed = normQ_iv * R_fixed
    K_fixed_iv = iv.mpf(32) * iv.exp(iv.mpf(4) * r_fixed) * (normQ_iv ** 3)
    contract_factor_iv = beta_iv * K_fixed_iv * R_fixed
    fixed_radius_ok = bool(
        inertia_ok
        and (eta_iv.b <= (R_fixed / iv.mpf(2)).a)
        and (contract_factor_iv.b < iv.mpf("1").a)
    )

    # 9. Outward positive Gram tests for transversality (B = [Q, D0/sqrt(6)]) and irreducibility (D0).
    B = np.hstack([Q, D0n])
    E_B = np.hstack([zeros_Q, E_D0n])
    Gb_raw = B.T @ B
    E_Gbraw = matmul_err_ub(B.T, E_B.T, B, E_B)
    Gb = 0.5 * (Gb_raw + Gb_raw.T)
    E_Gb = sym_err_ub(E_Gbraw, Gb)
    lmin_Gb_float = float(np.linalg.eigvalsh(Gb)[0])
    tr_shift = 0.5 * lmin_Gb_float
    Gb_s = Gb.copy()
    E_Gbs = E_Gb.copy()
    for i in range(Gb.shape[0]):
        mid_d, rad_d = iv_to_center_rad(iv.mpf(float(Gb[i, i])) - iv.mpf(tr_shift))
        Gb_s[i, i] = mid_d
        E_Gbs[i, i] = up(float(E_Gb[i, i]) + rad_d)
    tr_ok, tr_neg, tr_marg = outward_inertia_check(Gb_s, E_Gbs)

    G0_raw = D0.T @ D0
    E_G0raw = matmul_err_ub(D0.T, E_D0.T, D0, E_D0)
    G0 = 0.5 * (G0_raw + G0_raw.T)
    E_G0 = sym_err_ub(E_G0raw, G0)
    lmin_G0_float = float(np.linalg.eigvalsh(G0)[0])
    irr_shift = 0.5 * lmin_G0_float
    G0_s = G0.copy()
    E_G0s = E_G0.copy()
    for i in range(G0.shape[0]):
        mid_d, rad_d = iv_to_center_rad(iv.mpf(float(G0[i, i])) - iv.mpf(irr_shift))
        G0_s[i, i] = mid_d
        E_G0s[i, i] = up(float(E_G0[i, i]) + rad_d)
    irr_ok, irr_neg, irr_marg = outward_inertia_check(G0_s, E_G0s)

    # 10. Plaquette angle upper bound conditional on existence within the radius r.
    # For a0 in (-1, 1], acos(a0) = atan2(sqrt(1 - a0^2), a0), strictly decreasing in a0.
    a0_lo = iv.mpf(a0min_iv.a)
    if a0_lo.a <= iv.mpf("-1").a:
        ang0_ub_iv = iv.pi
    elif a0_lo.b >= iv.mpf("1").b:
        ang0_ub_iv = iv.mpf(0)
    else:
        ang0_ub_iv = iv.atan2(iv.sqrt(iv.mpf(1) - a0_lo ** 2), a0_lo)
    maxang_ub_iv = ang0_ub_iv + iv.mpf(4) * r_iv
    maxang_ub = iv_hi_f64(maxang_ub_iv)
    Un = U / np.linalg.norm(U, axis=-1, keepdims=True)
    maxang_float = float(max(v.max() for v in angles(Un).values()))

    # Explicit threshold gates matching Paper C Section 6 eq:seedbounds:
    # ||g|| < 1e-14, ||Q|| < 1.000001, sigma_min([Q, D0/sqrt(6)]) > 0.2 (i.e. lambda_min > 0.04),
    # and lambda_min(D0^T D0) > 0.28 (each well above the ball persistence margins 7r/sqrt(6) and 12r^2).
    grad_bound_ok = bool(grad_ub < 1e-14)
    normQ_bound_ok = bool(normQ_ub < 1.000001)
    transversality_ok = bool(tr_shift > 0.04 and tr_ok and tr_neg == 0)
    irreducible_ok = bool(irr_shift > 0.28 and irr_ok and irr_neg == 0)
    certificate_ok = bool(
        inertia_ok
        and grad_bound_ok
        and normQ_bound_ok
        and kantorovich_ok
        and fixed_radius_ok
        and transversality_ok
        and irreducible_ok
    )
    matrix_inertia_neg = hess_tests["minus_delta"]["neg"] if inertia_ok else None
    certified_critical_point_index = matrix_inertia_neg if certificate_ok else None

    rec = dict(
        checker="replay_hardened.py",
        file=u_path,
        D=D,
        L=L,
        n=n,
        slice_dim=m,
        gauge_rank=rk,
        W_float=float(action(Un)),
        H_radius_max=float(Hr.max()),
        D0_radius_max=float(E_D0.max()),
        grad_norm_ub=grad_ub,
        grad_bound_ok=grad_bound_ok,
        normQ2_ub=nQ2_ub,
        normQ_ub=normQ_ub,
        normQ_bound_ok=normQ_bound_ok,
        eig_absmin_float=absmin_float,
        index_float=index_float,
        delta=delta,
        hessian_tests=hess_tests,
        hessian_min_margin_lb=hess_min_margin_lb,
        inertia_ok=inertia_ok,
        matrix_inertia_neg=matrix_inertia_neg,
        certificate_ok=certificate_ok,
        certified_critical_point_index=certified_critical_point_index,
        certified_index=certified_critical_point_index,
        beta_ub=beta_ub,
        eta_ub=eta_ub,
        existence_radius_ub=r_ub,
        K_ub=K_ub,
        h_ub=h_ub,
        kantorovich_ok=kantorovich_ok,
        fixed_radius_R=1e-10,
        fixed_radius_contract_ub=iv_hi_f64(contract_factor_iv),
        fixed_radius_ok=fixed_radius_ok,
        joint_gram_test=dict(
            lmin_float=lmin_Gb_float,
            shift=tr_shift,
            ok=tr_ok,
            neg=tr_neg,
            min_margin_lb=tr_marg,
            certified_lmin_gt=tr_shift if transversality_ok else None,
        ),
        transversality_ok=transversality_ok,
        gauge_gram_test=dict(
            lmin_float=lmin_G0_float,
            shift=irr_shift,
            ok=irr_ok,
            neg=irr_neg,
            min_margin_lb=irr_marg,
            certified_lmin_gt=irr_shift if irreducible_ok else None,
        ),
        irreducible_ok=irreducible_ok,
        maxangle_float=maxang_float,
        maxangle_ub_conditional=maxang_ub,
        maxangle_ub_certified=maxang_ub if certificate_ok else None,
        radius_2pi_over_L2=2.0 * math.pi / (L ** 2),
        seconds_iv=t1 - t0,
        seconds=time.time() - t0,
    )
    print(json.dumps(rec, indent=2))
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        json.dump(rec, f, indent=2)
    if require_cert and not certificate_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
