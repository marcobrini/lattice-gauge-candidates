"""ym1926 Prop N: tau = fully frustrated Z2 field (every plaquette -1), even L.
Check H_off(tau U) = -H_off(U) exactly, and the two extreme witnesses."""
import sys; sys.path.insert(0, "scripts/ym1926")
import numpy as np
from hoff_ascent import Lattice, hoff_dense, qmul, rand_su2
from hoff_sparse import blocks, matvec, extreme, flux
def tau(lat):
    X = np.indices(lat.shape); N = lat.L**4; t = np.ones(lat.nl)
    for mu in range(4): t[mu*N:(mu+1)*N] = ((-1.)**sum(X[k] for k in range(mu))).ravel() if mu else 1.
    return t
for L in (2, 4):
    lat = Lattice(L); rng = np.random.default_rng(L); t = tau(lat)
    # every plaquette of tau is -1
    for mu, nu in lat.planes:
        a, b, c, d = lat.plaq_links(mu, nu); assert np.all(t[a]*t[b]*t[c]*t[d] == -1)
    worst = 0
    for trial in range(3):
        U = rand_su2(lat.nl, rng); x = rng.normal(size=3*lat.nl)
        y1 = matvec(blocks(lat, U), x); y2 = matvec(blocks(lat, t[:, None]*U), x)
        worst = max(worst, np.abs(y1 + y2).max())
    print(f"L={L}: all plaquettes of tau = -1; max |H_off(tau U)x + H_off(U)x| = {worst:.2e}")
    # witnesses: ym134 (i,j,i,j) gives lambda_min=-14; tau*(i,j,i,j) gives lambda_max=+14; ym1915 flux gives +14
    W = np.zeros((lat.nl, 4)); N = L**4
    for mu in range(4): W[mu*N:(mu+1)*N] = [0, 1, 0, 0] if mu % 2 == 0 else [0, 0, 1, 0]
    v0 = rng.normal(size=3*lat.nl)
    for name, U in [("ym134 (i,j,i,j)", W), ("tau*(i,j,i,j)", t[:, None]*W), ("ym1915 flux", flux(lat)), ("tau*flux", t[:, None]*flux(lat))]:
        Bk = blocks(lat, U)
        hi = extreme(Bk, 3*lat.nl, 1, v0, k=150); lo = extreme(Bk, 3*lat.nl, -1, v0, k=150)
        print(f"  L={L} {name:18s} lambda_max={hi[0]:+.10f} (res {hi[2]:.0e})  lambda_min={lo[0]:+.10f} (res {lo[2]:.0e})")
