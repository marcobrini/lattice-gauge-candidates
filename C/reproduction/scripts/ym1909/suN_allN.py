"""ym1909 Theorem P'_L(all N): eps <= C N^-3 L^-5 => flat, for EVERY N >= 2 and L >= 3.

Part 1: N = 2..N1-1 individually (suN_boot.check for L = 3..L0, suN_boot.tail for L > L0) with c = C/N^3.
Part 2: all N >= N1 at once, v = 1/N in [0, 1/N1], in v-scaled variables (ell ~ 1/v):
  q = v/sin(pi v) in [1/pi, 1/(pi(1-(pi v0)^2/6))];  Sh = sin(pi(1-v) t)/t  (t = 1/L)
  U = v^2 + Sh^2 q^2,  Wt = v + Sh q          (u = U/v^2 L^0..., w = L Wt / v)
  K = Khat / v^2,  Khat^2 = L^7 kap^2,  kap^2 = t(1-t)(4-3t) U^2 + 2 t (1-t)^2 U Wt v + (1-t)(4-3t) Wt^2 v^2
  eps = C v^3 t^5:  x = K eps = kap C v t^1.5;  M = gam x = v Mh,  Mh = gam kap C t^1.5
  delta/v = dh <= (eta/v)/sqrt(1-eta^2/4),  eta/v = Mh t + 1.5 C v^2 t^3
  (a) dh < 2 pi and 2 dh < pi;  y = pi - dh
  k/v^2/t^2 in [4 y^2 (1 - z^2/6)^2, 4 y^2], z = v y t
  s = v^2 sh,  sh/t^2 = C v t^3 + 4 Mh^2 t^2
  sig/(v t) = sqrt(k/(v t)^2 - 6 sh/t^2) - 2 sqrt6 sh v / t
  Lam/(v t)^2 = (1 - s) (sig/(v t))^2 - 18 sh/t^2
  (e) F(M)/(M v t) = C2 Mh/t - sig/(v t) + sqrt6 C v t^2 / Mh   [B = sqrt6 C v^3 t^3]
      last term = sqrt6 v sqrt(t) / (gam kap), bounded via kap^2 >= t A + v^2 Bc >= 2 v sqrt(t) sqrt(A Bc)
  (d') 2 sqrt6 C / (sig/(v t)) < (Lam/(v t)^2) / 48
Usage: python suN_allN.py C_num C_den N1 L0 out.json
"""
import json
import sys
from fractions import Fraction

from mpmath import iv

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import suN_boot as SB  # noqa: E402

iv.prec = 120
C2 = iv.sqrt(96)


def box(C, t, v):
    """t, v intervals with t <= 1/3, v <= 1/2. Returns (ok, info)."""
    pi = iv.pi
    v0 = iv.mpf(v.b)
    q = iv.mpf([(1 / pi).a, (1 / (pi * (1 - (pi * v0) ** 2 / 6))).b])
    zt = pi * (1 - v) * t
    Sh = pi * (1 - v) * iv.mpf([(1 - zt**2 / 6).a, 1])     # sin(z)/t with sin z/z in [1 - z^2/6, 1]
    Sh = iv.mpf([max(Sh.a, 0), Sh.b])
    U = v**2 + Sh**2 * q**2
    Wt = v + Sh * q
    A = (1 - t) * (4 - 3 * t) * U**2
    Bc = (1 - t) * (4 - 3 * t) * Wt**2
    kap2 = t * A + 2 * t * (1 - t) ** 2 * U * Wt * v + v**2 * Bc
    kap = iv.sqrt(iv.mpf([max(kap2.a, 0), kap2.b]))
    x = kap * C * v * t * iv.sqrt(t)
    if x.b >= 2:
        return False, {"why": "x"}
    gam = iv.mpf([1, (1 / iv.sqrt(1 - iv.mpf(x.b) ** 2 / 4)).b])
    Mh = gam * kap * C * t * iv.sqrt(t)
    etav = Mh * t + iv.mpf(1.5) * C * v**2 * t**3
    eta = etav * v
    if eta.b >= 2:
        return False, {"why": "eta"}
    dh = iv.mpf([0, (etav / iv.sqrt(1 - eta**2 / 4)).b])
    ok_a = dh.b < (2 * pi).a and (2 * dh).b < pi.a
    if not ok_a:
        return False, {"why": "(a)"}
    y = pi - dh
    z = v * y * t
    kt = iv.mpf([(4 * y**2 * (1 - z**2 / 6) ** 2).a, (4 * y**2).b])
    sht = C * v * t**3 + 4 * Mh**2 * t**2
    s = sht * t**2 * v**2
    if (kt - 6 * sht).a <= 0:
        return False, {"why": "k-6s"}
    sig = iv.sqrt(kt - 6 * sht) - 2 * iv.sqrt(6) * sht * t * v
    Lam = (1 - s) * sig**2 - 18 * sht
    if sig.a <= 0 or Lam.a <= 0:
        return False, {"why": "sig/Lam"}
    # (e): C2 Mh/t - sig + B/(M v t),  B/(M v t) = sqrt6 C v t^2 / Mh = sqrt6 v sqrt(t) / (gam kap)
    # v sqrt(t) / kap <= v sqrt(t) / sqrt(t A + v^2 Bc) <= sqrt(v sqrt t) / (4 A Bc)^(1/4)
    #   [t A + v^2 Bc >= 2 v sqrt(t) sqrt(A Bc)]
    third_up = iv.sqrt(6) * iv.sqrt(v * iv.sqrt(t)) / iv.sqrt(iv.sqrt(4 * A * Bc))
    third_dir = None
    if kap.a > 0:
        third_dir = iv.sqrt(6) * v * iv.sqrt(t) / (gam * kap)
        third = iv.mpf([0, min(third_dir.b, third_up.b)])
    else:
        third = iv.mpf([0, third_up.b])
    Mh_t = gam * kap * C * iv.sqrt(t)                    # = Mh / t exactly, finite at t = 0
    e = C2 * Mh_t - sig + third
    d = 2 * iv.sqrt(6) * C / sig
    ok = e.b < 0 and d.b < (Lam / 48).a
    f = lambda w: [float(w.a), float(w.b)]
    return bool(ok), dict(kap=f(kap), Mh=f(Mh), dh=f(dh), sig=f(sig), Lam=f(Lam), e=f(e), d=f(d), Lam48=f(Lam / 48))


if __name__ == "__main__":
    C = Fraction(int(sys.argv[1]), int(sys.argv[2]))
    N1 = int(sys.argv[3])
    L0 = int(sys.argv[4])
    out = sys.argv[5]
    Ci = iv.mpf(C.numerator) / C.denominator
    res = dict(C=str(C), N1=N1, L0=L0, perN={}, box={})
    allok = True
    for N in range(2, N1):
        c = C / N**3
        fails = []
        for L in range(3, L0 + 1):
            ok, info = SB.check(N, L, (iv.mpf(c.numerator) / c.denominator) / iv.mpf(L) ** 5)
            if not ok:
                fails.append(L)
        okt, tinfo = SB.tail(N, c, L0)
        res["perN"][N] = dict(fails=fails, tail=okt)
        allok &= (not fails) and okt
        print("N=%d c=C/N^3 fails=%s tail=%s" % (N, fails[:5], okt), flush=True)
    v = iv.mpf([0, 1]) / N1
    boxfails = []
    for L in range(3, L0 + 1):
        t = iv.mpf(1) / L
        ok, info = box(Ci, t, v)
        res["box"][L] = dict(ok=ok, **info)
        if not ok:
            boxfails.append(L)
    # tail in t, split into pieces for tightness
    pieces = [(iv.mpf(0), iv.mpf(1) / (4 * L0)), (iv.mpf(1) / (4 * L0), iv.mpf(1) / (2 * L0)),
              (iv.mpf(1) / (2 * L0), iv.mpf(1) / L0)]
    tails = []
    for lo, hi in pieces:
        ok, info = box(Ci, iv.mpf([lo.a, hi.b]), v)
        tails.append(dict(t=[float(lo.a), float(hi.b)], ok=ok, **info))
    res["tail"] = tails
    okbox = not boxfails and all(x["ok"] for x in tails)
    print("box N>=%d: finite L fails=%s tail=%s" % (N1, boxfails[:8], [x["ok"] for x in tails]), flush=True)
    if not okbox:
        print(json.dumps([res["box"].get(L) for L in boxfails[:3]]), json.dumps(tails))
    allok &= okbox
    res["all_ok"] = allok
    print("THEOREM: eps <= (%s) N^-3 L^-5 certified for all N>=2, L>=3: %s" % (C, allok))
    json.dump(res, open(out, "w"), indent=1)
