"""ym1909 Theorem P'_L(N): curvature bootstrap (ym1866 Step 6 at general N): eps <= c_N L^-5, all L >= 3.

Same notation as suN_all_L.py.  M = Ebar (a-priori cap from the explicit gauge), then
  (a),(b),(c) with M in delta and s;
  (e)  F(M) < 0,  F(e) = C2 e^2 - sigma e + sqrt6 L^2 eps,  C2 = sqrt(96)
  (d') r_- <= 2 sqrt6 L^2 eps / sigma < Lam / 48.
Usage: python suN_boot.py L0 Ns ms out.json
"""
import json
import sys
from fractions import Fraction

from mpmath import iv

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from suN_all_L import closed_form  # noqa: E402

iv.prec = 120
C2 = iv.sqrt(96)


def check(N, L, eps):
    pi = iv.pi
    aN = 2 * pi * (N - 1) / N
    ell = iv.sin(aN / (2 * L)) / iv.sin(aN / 2)
    al, be, ga = closed_form(L)
    u = 1 + ell**2 * L**2
    w = L + ell * L**2
    K = iv.sqrt(al * u**2 + 2 * be * u * w + ga * w**2)
    x = K * eps
    if x.b >= 2:
        return False, {"why": "K eps >= 2"}
    M = x / iv.sqrt(1 - iv.mpf(x.b) ** 2 / 4)
    eta = M / L + 3 * (L // 2) * L * eps
    if eta.b >= 2:
        return False, {"why": "eta"}
    delta = iv.mpf([0, (eta / iv.sqrt(1 - eta**2 / 4)).b])
    if not ((N * delta).b < (2 * pi).a and (2 * delta).b < (pi / N).a):
        return False, {"why": "(a)"}
    k = 4 * iv.sin((pi / N - delta) / L) ** 2
    s = eps + 4 * M**2 / L**4
    if (k - 6 * s).a <= 0:
        return False, {"why": "k-6s"}
    sigma = iv.sqrt(k - 6 * s) - 2 * iv.sqrt(6) * s
    Lam = (1 - s) * sigma**2 - 18 * s
    if sigma.a <= 0 or Lam.a <= 0:
        return False, {"why": "sigma/Lam"}
    B = iv.sqrt(6) * L**2 * eps
    FM = C2 * M**2 - sigma * M + B
    rminus = 2 * B / sigma
    ok = FM.b < 0 and rminus.b < (Lam / 48).a
    f = lambda z: [float(z.a), float(z.b)]
    return bool(ok), dict(M=f(M), sigma=f(sigma), Lam=f(Lam), FM=f(FM), rminus=f(rminus), Lam48=f(Lam / 48))


def tail(N, c, L0):
    pi = iv.pi
    c = iv.mpf(c.numerator) / c.denominator
    t = iv.mpf([0, 1]) / L0
    b = pi * (N - 1) / N
    sn = iv.sin(pi / N)
    lam = iv.mpf([(b * (1 - (b * t) ** 2 / 6) / sn).a, (b / sn).b])
    u = 1 + lam**2
    wp = 1 + lam
    kap = iv.sqrt((1 - t) * (4 - 3 * t) * (u**2 * t + wp**2) + 2 * t * (1 - t) ** 2 * u * wp)
    xh = (kap * c * iv.mpf(1) / iv.sqrt(iv.mpf(L0) ** 3)).b         # K eps = kap c t^1.5
    gam = iv.mpf([1, (1 / iv.sqrt(1 - iv.mpf(xh) ** 2 / 4)).b])
    Mt = gam * kap * c                                               # M / t^1.5
    t05 = iv.sqrt(t)
    eta = Mt * t * t05 * t + iv.mpf(1.5) * c * t**3                  # M/L + 1.5 L^2 eps
    eta = iv.mpf([0, eta.b])
    delta = iv.mpf([0, (eta / iv.sqrt(1 - eta**2 / 4)).b])
    ok_a = (N * delta).b < (2 * pi).a and (2 * delta).b < (pi / N).a
    y = pi / N - delta
    k_t2 = iv.mpf([(4 * y**2 * (1 - (t * y) ** 2 / 6) ** 2).a, (4 * y**2).b])
    s_t2 = c * t**3 + 4 * Mt**2 * t**5                                # s = c t^5 + 4 M^2 t^4
    s = s_t2 * t**2
    sig_t = iv.sqrt(k_t2 - 6 * s_t2) - 2 * iv.sqrt(6) * s_t2 * t
    Lam_t2 = (1 - s) * sig_t**2 - 18 * s_t2
    # (e): F(M)/(M t) = C2 M/t - sigma/t + sqrt6 L^2 eps/(M t) ; M/t = Mt t^0.5 ; L^2 eps/(M t) = c t^0.5 / Mt
    e_scaled = C2 * Mt * t05 - sig_t + iv.sqrt(6) * c * t05 / Mt
    d_scaled_l = 2 * iv.sqrt(6) * c / sig_t                          # r_-/t^2
    ok = bool(ok_a and sig_t.a > 0 and Lam_t2.a > 0 and e_scaled.b < 0 and d_scaled_l.b < (Lam_t2 / 48).a)
    f = lambda z: [float(z.a), float(z.b)]
    return ok, dict(kappa=f(kap), Mt=f(Mt), delta=f(delta), sigma_t=f(sig_t), Lam_t2=f(Lam_t2),
                    e_scaled=f(e_scaled), rminus_t2=f(d_scaled_l), Lam_t2_48=f(Lam_t2 / 48))


if __name__ == "__main__":
    L0 = int(sys.argv[1])
    Ns = [int(x) for x in sys.argv[2].split(",")]
    ms = [int(x) for x in sys.argv[3].split(",")]
    out = sys.argv[4]
    res = {}
    for N in Ns:
        res[N] = None
        for m in sorted(ms):
            c = Fraction(1, m)
            rows = []
            for L in range(3, L0 + 1):
                eps = (iv.mpf(c.numerator) / c.denominator) / iv.mpf(L) ** 5
                ok, info = check(N, L, eps)
                rows.append(dict(L=L, ok=ok, **info))
            okt, tinfo = tail(N, c, L0)
            fails = [r["L"] for r in rows if not r["ok"]]
            allok = okt and not fails
            print("N=%d c=1/%d fails=%s tail=%s all=%s" % (N, m, fails[:6], okt, allok), flush=True)
            if allok:
                res[N] = dict(c="1/%d" % m, tail=tinfo, rows=rows)
                break
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({N: (v["c"] if v else None) for N, v in res.items()}))
