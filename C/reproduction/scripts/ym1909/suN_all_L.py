"""ym1909 Theorem P_L(N): all-L flatness radius for SU(N) Wilson critical points on T^4_L.

Every SU(N) Wilson critical point on T^4_L (L >= 3) with max_p ||U_p - 1||_F <= c_N L^(-11/2) is flat.
Interval arithmetic (mpmath.iv, 120 bits) for every inequality of the ym1909 report, sect. 2:

  a_N   = 2 pi (N-1)/N                     (centre-seam spread bound of the Polyakov loops)
  ell   = sin(a_N/(2L)) / sin(a_N/2)        (conjugation-Lipschitz constant of the spectral L-th root, chordal F)
  K^2   = alpha u^2 + 2 beta u w + gamma w^2, u = 1 + ell^2 L^2, w = L + ell L^2   (ym1866 (2.3), same counts)
  Ebar  = g(K eps) K eps,  g(x) = 2 asin(x/2)/x <= 1/sqrt(1-x^2/4)   (chord -> geodesic)
  eta   = Ebar/L + 3 floor(L/2) L eps,  delta = 2 asin(eta/2) <= eta/sqrt(1-eta^2/4)
  (a)   N delta < 2 pi  and  2 delta < pi/N               (fit interior, spread of H_mu <= (a_N + 2 delta)/L)
  k     = 4 sin^2((pi/N - delta)/L)
  s     = eps + 4 Ebar^2 / L^4
  (b)   sigma = sqrt(k - 6 s) - 2 sqrt6 s > 0
  (c)   Lam = (1 - s) sigma^2 - 18 s > 0
  (d)   Ebar < Lam / 48
Tail L > L0: same conditions in the scaled variable t = 1/L in [0, 1/L0] with eps = c t^5.5.
Usage: python suN_all_L.py N c_num c_den L0 [out.json]
"""
import json
import sys
from fractions import Fraction

from mpmath import iv

iv.prec = 120


def closed_form(L):
    return L**4 * (L - 1) * (4 * L - 3), L**3 * (L - 1) ** 2, L**3 * (L - 1) * (4 * L - 3)


def sums_brute(L):
    alpha = beta = gamma = 0
    for mu in range(4):
        others = [nu for nu in range(4) if nu != mu]
        for a in range(L):
            for b in range(L):
                for c in range(L):
                    xs = dict(zip(others, (a, b, c)))
                    B = sum(xs[nu] for nu in others if nu > mu)
                    A = sum(xs[nu] for nu in others if nu < mu)
                    alpha += L * B * B
                    beta += B * A
                    gamma += A * A
    return alpha, beta, gamma


def g_chord(x):
    # 2 asin(x/2)/x, increasing in x; x is an interval with x.a > 0 or containing 0
    if x.b == 0:
        return iv.mpf(1)
    xb = iv.mpf(x.b)
    return iv.mpf([1, (1 / iv.sqrt(1 - xb**2 / 4)).b])   # asin y <= y / sqrt(1 - y^2)


def check(N, L, eps):
    pi = iv.pi
    aN = 2 * pi * (N - 1) / N
    ell = iv.sin(aN / (2 * L)) / iv.sin(aN / 2)
    al, be, ga = closed_form(L)
    u = 1 + ell**2 * L**2
    w = L + ell * L**2
    K2 = al * u**2 + 2 * be * u * w + ga * w**2
    K = iv.sqrt(K2)
    x = K * eps
    if x.b >= 2:
        return False, {"why": "K eps >= 2"}
    Eb = g_chord(x) * x
    eta = Eb / L + 3 * (L // 2) * L * eps
    if eta.b >= 2:
        return False, {"why": "eta >= 2"}
    delta = iv.mpf([0, (eta / iv.sqrt(1 - eta**2 / 4)).b])   # 2 asin(eta/2) <= eta / sqrt(1 - eta^2/4)
    ok_a = (N * delta).b < (2 * pi).a and (2 * delta).b < (pi / N).a
    if not ok_a:
        return False, {"why": "(a)"}
    k = 4 * iv.sin((pi / N - delta) / L) ** 2
    s = eps + 4 * Eb**2 / L**4
    if (k - 6 * s).a <= 0:
        return False, {"why": "k-6s"}
    sigma = iv.sqrt(k - 6 * s) - 2 * iv.sqrt(6) * s
    Lam = (1 - s) * sigma**2 - 18 * s
    ok = sigma.a > 0 and Lam.a > 0 and Eb.b < (Lam / 48).a
    f = lambda z: [float(z.a), float(z.b)]
    return ok, dict(ell=f(ell), K=f(K), Ebar=f(Eb), delta=f(delta), k=f(k), s=f(s), sigma=f(sigma),
                    Lam=f(Lam), Lam_over_48=f(Lam / 48))


def tail(N, c, L0):
    pi = iv.pi
    c = iv.mpf(c.numerator) / c.denominator
    t = iv.mpf([0, 1]) / L0
    b = pi * (N - 1) / N
    sn = iv.sin(pi / N)
    lam_hi = b / sn
    lam_lo = b * (1 - (b * t) ** 2 / 6) / sn          # sin y >= y - y^3/6
    lam = iv.mpf([lam_lo.a, lam_hi.b])                 # ell / t = ell L
    u = 1 + lam**2
    wp = 1 + lam
    kap2 = (1 - t) * (4 - 3 * t) * (u**2 * t + wp**2) + 2 * t * (1 - t) ** 2 * u * wp
    kap = iv.sqrt(kap2)
    t2max = iv.mpf(1) / L0**2
    x_hi = (kap * c * t2max).b                          # K eps = kap c t^2
    gmax = (1 / iv.sqrt(1 - iv.mpf(x_hi) ** 2 / 4)).b
    gam = iv.mpf([1, gmax])
    Eb_t2 = gam * kap * c                               # Ebar / t^2
    t35 = iv.sqrt(t**7)
    eta = Eb_t2 * t**3 + iv.mpf(1.5) * c * t35          # 3 floor(L/2) L eps <= 1.5 c t^3.5
    eta = iv.mpf([0, eta.b])
    delta = iv.mpf([0, (eta / iv.sqrt(1 - eta**2 / 4)).b])
    ok_a = (N * delta).b < (2 * pi).a and (2 * delta).b < (pi / N).a
    y = pi / N - delta
    xx = t * y
    k_t2 = 4 * y**2 * (1 - xx**2 / 6) ** 2
    k_t2 = iv.mpf([k_t2.a, (4 * y**2).b])
    s_t2 = c * t35 + 4 * Eb_t2**2 * t**6
    s = s_t2 * t**2
    s_t = s_t2 * t
    sig_t = iv.sqrt(k_t2 - 6 * s_t2) - 2 * iv.sqrt(6) * s_t
    Lam_t2 = (1 - s) * sig_t**2 - 18 * s_t2
    ok = bool(ok_a and sig_t.a > 0 and Lam_t2.a > 0 and Eb_t2.b < (Lam_t2 / 48).a)
    f = lambda z: [float(z.a), float(z.b)]
    return ok, dict(t=f(t), lam=f(lam), kappa=f(kap), Ebar_t2=f(Eb_t2), delta=f(delta), k_t2=f(k_t2),
                    s_t2=f(s_t2), sigma_t=f(sig_t), Lam_t2=f(Lam_t2), Lam_t2_over_48=f(Lam_t2 / 48))


def run(N, c, L0, verbose=True):
    rows, allok = [], True
    for L in range(3, L0 + 1):
        eps = (iv.mpf(c.numerator) / c.denominator) / iv.sqrt(iv.mpf(L) ** 11)
        ok, info = check(N, L, eps)
        allok &= ok
        rows.append(dict(L=L, ok=ok, **info))
        if not ok and verbose:
            print("FAIL N=%d L=%d" % (N, L), info)
    okt, tinfo = tail(N, c, L0)
    allok &= okt
    return allok, rows, okt, tinfo


if __name__ == "__main__":
    N = int(sys.argv[1])
    c = Fraction(int(sys.argv[2]), int(sys.argv[3]))
    L0 = int(sys.argv[4])
    out = sys.argv[5] if len(sys.argv) > 5 else None
    for L in range(3, 9):
        assert sums_brute(L) == closed_form(L), L
    allok, rows, okt, tinfo = run(N, c, L0)
    print("N=%d c=%s finite L=3..%d: %s  tail L>%d: %s" % (N, c, L0, all(r["ok"] for r in rows), L0, okt))
    print(json.dumps(tinfo))
    print("THEOREM CONSTANT c_N =", c, "for N =", N, "certified for all L>=3:", allok)
    if out:
        json.dump(dict(N=N, c=str(c), L0=L0, all_ok=allok, finite=rows, tail=tinfo,
                       closed_form_vs_brute="pass L=3..8"), open(out, "w"), indent=1)
