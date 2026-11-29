"""Discriminating pass/fail verification gate for Paper D illustrations and exact enclosure.

Preserves the six pinned illustration scripts under scripts/ untouched while
providing an explicit pass/fail verifier (no bare Python `assert`, safe under `-O`):
  1. Verifies two-sided face remainder semidefiniteness 3I - C/2 +/- Q >= 0 (min
     eigenvalues >= -1e-12) and the single-plaquette center-negation identities
     Q(-P) = -Q(P), C(-P) = C(P) (to 1e-13) across 2,000 random plaquettes.
  2. Verifies full-lattice center negation on the 2^4 torus: the alternating sign
     field tau satisfies tau_p = -1 on every plaquette; for each of three seeded
     random SU(2) link fields U and one standard-Gaussian test vector x, the
     measured probe residual max |H_off(tau*U)x + H_off(U)x| <= 1e-12; and
     Lanczos Ritz estimates with a 150-step cap (via hoff_sparse.extreme) for the
     witness W and negated witness tau*W match lambda_min(W) = -14 and
     lambda_max(tau*W) = +14 within 1e-9.
  3. Verifies the explicit +14*beta parity witnesses (at beta = 1) on five torus
     shapes (2^4, 3x2^3, 3x3x2x2, 5x3x2x4, 3x5x4x2) with residual <= 1e-11 and
     lambda_max = 14 within 1e-11.
  4. Verifies the exact rational series enclosure for beta_c in Proposition prop:ceiling:
     (3 - 14*beta)*J_2(beta^2) + 2*beta^2*J_3(beta^2) > 0 at 0.2165092513 and < 0 at
     0.2165092514 using exact Python Fraction arithmetic with tail bound (16/15)*(j=6 term).
  5. Supports `--self-test` proving that (a) inverting the closing corner twist
     -R.T -> -R, (b) breaking the alternating sign field tau in the full-lattice
     center-negation check, and (c) mutating a parity witness vector on (2,2,2,2)
     all fail cleanly (raising RuntimeError, corresponding to exit 1 in normal mode)
     under both `python3` and `python3 -O`.
"""
import argparse
import math
import sys
from fractions import Fraction
from pathlib import Path
import numpy as np

REPRO_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(REPRO_DIR / "scripts" / "ym1926"))
sys.path.insert(0, str(REPRO_DIR / "scripts" / "ym1930"))
from hoff_ascent import Lattice, rand_su2, rot  # noqa: E402
from hoff_sparse import blocks, extreme, matvec  # noqa: E402
import parity_witness as pw  # noqa: E402


def fail(msg):
    sys.stderr.write(f"FAIL: {msg}\n")
    raise RuntimeError(msg)


def remainder_mats(P, invert_closing_twist=False):
    w0, u = P[0], P[1:]
    ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
    K = w0 * np.eye(3) - ux
    Q = np.zeros((12, 12))
    for i in range(4):
        for j in range(i + 1, 4):
            Q[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = K
            Q[3 * j : 3 * j + 3, 3 * i : 3 * i + 3] = K.T
    R = rot(P)
    I = np.eye(3)
    D = np.zeros((4, 12, 3))
    for k, (a, b) in enumerate([(0, 1), (1, 2), (2, 3)]):
        D[k][3 * a : 3 * a + 3] = I
        D[k][3 * b : 3 * b + 3] = -I
    D[3][9:12] = I
    D[3][0:3] = (-R) if invert_closing_twist else (-R.T)
    C = sum(Dk @ Dk.T for Dk in D)
    return Q, C


def check_face_and_negation(n_samples=2000, invert_closing_twist=False):
    rng = np.random.default_rng(5)
    worst_lo = math.inf
    worst_hi = math.inf
    for _ in range(n_samples):
        P = rng.normal(size=4)
        P /= np.linalg.norm(P)
        Q, C = remainder_mats(P, invert_closing_twist=invert_closing_twist)
        e_hi = float(np.linalg.eigvalsh(3.0 * np.eye(12) - 0.5 * C - Q).min())
        e_lo = float(np.linalg.eigvalsh(3.0 * np.eye(12) - 0.5 * C + Q).min())
        worst_hi = min(worst_hi, e_hi)
        worst_lo = min(worst_lo, e_lo)
        Q2, C2 = remainder_mats(-P, invert_closing_twist=invert_closing_twist)
        if not (np.allclose(Q2, -Q, atol=1e-13, rtol=0.0) and np.allclose(C2, C, atol=1e-13, rtol=0.0)):
            fail("center-negation identity failed")
    if worst_hi < -1e-12 or worst_lo < -1e-12:
        fail(
            f"face remainder semidefiniteness violated: worst_hi={worst_hi:.6e}, worst_lo={worst_lo:.6e}"
        )
    return worst_hi, worst_lo


def check_parity_witnesses(mutate_first_entry=False):
    shapes = (
        [(2, 2, 2, 2)]
        if mutate_first_entry
        else [(2, 2, 2, 2), (3, 2, 2, 2), (3, 3, 2, 2), (5, 3, 2, 4), (3, 5, 4, 2)]
    )
    results = []
    for shape in shapes:
        tor, U, x = pw.build(shape)
        if mutate_first_entry:
            x = x.copy()
            nz = int(np.flatnonzero(x)[0])
            x[nz] = -x[nz]
        H = pw.hoff(tor, U)
        res = float(np.linalg.norm(H @ x - 14.0 * x) / np.linalg.norm(x))
        ev = np.linalg.eigvalsh(H)
        lmax = float(ev[-1])
        if res > 1e-11:
            fail(f"parity witness residual too large on {shape}: {res:.6e}")
        if abs(lmax - 14.0) > 1e-11:
            fail(f"parity witness lambda_max mismatch on {shape}: {lmax:.12f}")
        results.append((shape, res, lmax))
    return results


def check_exact_beta_c_enclosure():
    def j_bounds(nu, s, n_trunc=5):
        partial = Fraction(0)
        for j in range(n_trunc + 1):
            partial += (s ** j) / (math.factorial(j) * math.factorial(j + nu))
        term6 = (s ** (n_trunc + 1)) / (math.factorial(n_trunc + 1) * math.factorial(n_trunc + 1 + nu))
        tail_ub = Fraction(16, 15) * term6
        return partial, partial + tail_ub

    b_lo = Fraction(2165092513, 10 ** 10)
    b_hi = Fraction(2165092514, 10 ** 10)

    # At b_lo: (3 - 14*b_lo) < 0, so lower bound uses upper bound of J_2 and lower bound of J_3.
    j2_lo_l, j2_lo_u = j_bounds(2, b_lo * b_lo)
    j3_lo_l, j3_lo_u = j_bounds(3, b_lo * b_lo)
    coeff_lo = 3 - 14 * b_lo
    val_lo_lb = coeff_lo * j2_lo_u + 2 * (b_lo * b_lo) * j3_lo_l
    val_lo_ub = coeff_lo * j2_lo_l + 2 * (b_lo * b_lo) * j3_lo_u
    if not (Fraction(168, 10 ** 13) < val_lo_lb <= val_lo_ub < Fraction(169, 10 ** 13)):
        fail(f"left endpoint enclosure failed: [{float(val_lo_lb):.6e}, {float(val_lo_ub):.6e}]")

    # At b_hi: (3 - 14*b_hi) < 0, so upper bound uses lower bound of J_2 and upper bound of J_3.
    j2_hi_l, j2_hi_u = j_bounds(2, b_hi * b_hi)
    j3_hi_l, j3_hi_u = j_bounds(3, b_hi * b_hi)
    coeff_hi = 3 - 14 * b_hi
    val_hi_lb = coeff_hi * j2_hi_u + 2 * (b_hi * b_hi) * j3_hi_l
    val_hi_ub = coeff_hi * j2_hi_l + 2 * (b_hi * b_hi) * j3_hi_u
    if not (Fraction(-680, 10 ** 12) < val_hi_lb <= val_hi_ub < Fraction(-679, 10 ** 12)):
        fail(f"right endpoint enclosure failed: [{float(val_hi_lb):.6e}, {float(val_hi_ub):.6e}]")
    return (float(val_lo_lb), float(val_lo_ub)), (float(val_hi_lb), float(val_hi_ub))


def check_lattice_negation(break_tau=False):
    """Verify full-lattice center negation H_off(tau U) = -H_off(U) and witness spectrum on 2^4."""
    lat = Lattice(2)
    rng = np.random.default_rng(2)
    X = np.indices(lat.shape)
    N = lat.L ** 4
    t = np.ones(lat.nl)
    for mu in range(4):
        if mu:
            t[mu * N : (mu + 1) * N] = ((-1.0) ** sum(X[k] for k in range(mu))).ravel()
    if break_tau:
        t[0] = -t[0]
    for mu, nu in lat.planes:
        a, b, c, d = lat.plaq_links(mu, nu)
        if not bool(np.all(t[a] * t[b] * t[c] * t[d] == -1.0)):
            fail("center-negation field tau failed plaquette=-1 check")
    worst = 0.0
    for _ in range(3):
        U = rand_su2(lat.nl, rng)
        x = rng.normal(size=3 * lat.nl)
        y1 = matvec(blocks(lat, U), x)
        y2 = matvec(blocks(lat, t[:, None] * U), x)
        worst = max(worst, float(np.abs(y1 + y2).max()))
    if worst > 1e-12:
        fail(f"lattice center-negation residual too large: {worst:.6e}")
    W = np.zeros((lat.nl, 4))
    for mu in range(4):
        W[mu * N : (mu + 1) * N] = [0, 1, 0, 0] if mu % 2 == 0 else [0, 0, 1, 0]
    v0 = rng.normal(size=3 * lat.nl)
    lo_W = float(extreme(blocks(lat, W), 3 * lat.nl, -1, v0, k=150)[0])
    hi_tW = float(extreme(blocks(lat, t[:, None] * W), 3 * lat.nl, 1, v0, k=150)[0])
    if abs(lo_W + 14.0) > 1e-9 or abs(hi_tW - 14.0) > 1e-9:
        fail(f"lattice negation witness spectrum mismatch: lo_W={lo_W:.12f}, hi_tW={hi_tW:.12f}")
    return worst, lo_W, hi_tW


def run_self_test():
    """Confirm inverted closing twist, broken tau, and mutated parity witness all fail even under -O."""
    twist_rejected = False
    try:
        check_face_and_negation(n_samples=100, invert_closing_twist=True)
    except RuntimeError:
        twist_rejected = True
    if not twist_rejected:
        sys.stderr.write("SELF-TEST FAIL: inverted closing twist -R was not rejected!\n")
        sys.exit(1)

    tau_rejected = False
    try:
        check_lattice_negation(break_tau=True)
    except RuntimeError:
        tau_rejected = True
    if not tau_rejected:
        sys.stderr.write("SELF-TEST FAIL: broken tau negation field was not rejected!\n")
        sys.exit(1)

    parity_rejected = False
    try:
        check_parity_witnesses(mutate_first_entry=True)
    except RuntimeError:
        parity_rejected = True
    if not parity_rejected:
        sys.stderr.write("SELF-TEST FAIL: mutated parity witness was not rejected!\n")
        sys.exit(1)

    print(
        f"SELF-TEST PASS (__debug__={__debug__}): inverted closing twist (-R), broken tau field, and mutated parity witness all cleanly rejected."
    )


def main():
    parser = argparse.ArgumentParser(description="Discriminating verification gate for Paper D.")
    parser.add_argument("--self-test", action="store_true", help="Run negative mutation controls and exit.")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    try:
        whi, wlo = check_face_and_negation()
        neg_worst, lo_W, hi_tW = check_lattice_negation()
        par = check_parity_witnesses()
        enc_lo, enc_hi = check_exact_beta_c_enclosure()
        print(f"Face/negation PASS: min eig (3I-C/2-Q)={whi:.3e}, (3I-C/2+Q)={wlo:.3e}")
        print(f"Lattice negation PASS (2^4): max |H_off(tau U)x + H_off(U)x|={neg_worst:.2e}, lam_min(W)={lo_W:.10f}, lam_max(tau W)={hi_tW:.10f}")
        for shape, res, lmax in par:
            print(f"Parity witness {shape} PASS: residual={res:.2e}, lam_max={lmax:.12f}")
        print(
            f"Exact rational beta_c enclosure PASS: left=[{enc_lo[0]:.6e}, {enc_lo[1]:.6e}] > 0, "
            f"right=[{enc_hi[0]:.6e}, {enc_hi[1]:.6e}] < 0"
        )
    except RuntimeError:
        sys.exit(1)


if __name__ == "__main__":
    main()
