"""Standalone multiprecision replay of the three crossing estimates in Section 8.

Evaluates the distinct-coupling covariances on the equal-coupling diagonal directly
from Paper B's series formulas (eq:su2Z), (eq:Y3Z), and (eq:Z40) — numbered (15),
(20), and (21) in the compiled PDF — using mpmath >= 1.3.0 at 80 decimal digits.

Hardened v3 verifier:
  - Uses explicit failure branches (no bare Python `assert`), safe under `python3 -O`.
  - Explicitly distinguishes and verifies BOTH:
      (1) archive byte identity via SHA-256 of data/sigma_branch_in_z4.json and
          archive/row18_ym3970_corrections_and_adams_scope.json; and
      (2) numerical agreement against the archived crossing values within explicit
          documented absolute tolerances (|Delta| < 1e-22 for the 30-digit SU(2)
          string, < 1e-47 for the 50-digit SO(3) strings) and 5-decimal table match.
  - Supports `--self-test` proving that a 5e-21 root perturbation or archive byte
    alteration is rejected with exit code 1 under both `python3` and `python3 -O`.

Note: these are numerical root estimates from truncated Bessel series, not certified
global sign intervals or uniqueness proofs.
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path
import mpmath as mp


ROOT = Path(__file__).resolve().parent
EXPECTED_ARCHIVE_SHA256 = {
    "data/sigma_branch_in_z4.json": "e6a94f23074fa94d7a4897e199676a97d6cbf816ade8d4da038706ac2a8aaf4a",
    "archive/row18_ym3970_corrections_and_adams_scope.json": "9f932c7667a666374eaf37da8e969db285f410efbbb952d665069fcbfdd10217",
}
TOL_SU2 = mp.mpf("1e-22")
TOL_SO3 = mp.mpf("1e-47")
TOL_TRUNC = mp.mpf("1e-50")


def require(cond, msg):
    if not cond:
        sys.stderr.write(f"FAIL: {msg}\n")
        raise RuntimeError(msg)


def verify_archive_hashes(rel_paths=None):
    targets = EXPECTED_ARCHIVE_SHA256 if rel_paths is None else rel_paths
    for rel, expected in targets.items():
        p = ROOT / rel
        require(p.is_file(), f"missing archived file {rel}")
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        require(actual == expected, f"SHA-256 mismatch for {rel}: got {actual}, expected {expected}")


def su2_sigma32_cov(beta, n_max=120):
    """Distinct-face covariance on Sigma_32 for SU(2) half-trace from (eq:su2Z)."""
    b = mp.mpf(beta)
    iv = [mp.besseli(k, b) for k in range(0, n_max + 2)]
    i1 = iv[1]
    i1p = (iv[0] + iv[2]) / 2
    r_sum = mp.mpf(0)
    r_p = mp.mpf(0)
    r_pq = mp.mpf(0)
    for n in range(1, n_max + 1):
        in_val = iv[n]
        in_p = (iv[n - 1] + iv[n + 1]) / 2
        a = in_val / i1
        ap = (in_p * i1 - in_val * i1p) / (i1 * i1)
        w = (-1) ** (n - 1) * n
        r_sum += w * (a ** 32)
        r_p += w * ap * (a ** 31)
        r_pq += w * (ap ** 2) * (a ** 30)
    return r_pq / r_sum - (r_p / r_sum) ** 2


def so3_c_table(beta, j_max):
    """Return [(c_j, c_j')] for j = 0..j_max with c_j(b) = e^b (I_j(2b) - I_{j+1}(2b))."""
    b = mp.mpf(beta)
    x = 2 * b
    iv = [mp.besseli(k, x) for k in range(0, j_max + 3)]
    eb = mp.exp(b)
    out = []
    for j in range(0, j_max + 1):
        ij = iv[j]
        ij1 = iv[j + 1]
        ijp = iv[1] if j == 0 else (iv[j - 1] + iv[j + 1]) / 2
        ij1p = (iv[j] + iv[j + 2]) / 2
        cj = eb * (ij - ij1)
        cjp = eb * ((ij - ij1) + 2 * (ijp - ij1p))
        out.append((cj, cjp))
    return out


def so3_y3_cov(beta, j_max=60):
    """Distinct-face covariance on Y_3 for SO(3) defining character from (eq:Y3Z)."""
    tbl = so3_c_table(beta, j_max)
    c0, c0p = tbl[0]
    s_sum = mp.mpf(0)
    s_p = mp.mpf(0)
    s_pq = mp.mpf(0)
    for j, (cj, cjp) in enumerate(tbl):
        r = cj / c0
        rp = (cjp * c0 - cj * c0p) / (c0 * c0)
        w = mp.mpf((-1) ** j) / ((2 * j + 1) ** 3)
        s_sum += w * (r ** 3)
        s_p += w * rp * (r ** 2)
        s_pq += w * (rp ** 2) * r
    return s_pq / s_sum - (s_p / s_sum) ** 2


def so3_sigma40_cov(beta, j_max=35):
    """Cross-sheet covariance (p in Sigma_8, q in Sigma_32) on Sigma_40 from (eq:Z40)."""
    tbl = so3_c_table(beta, 2 * j_max)
    c0, c0p = tbl[0]
    vals = [(cj / c0, (cjp * c0 - cj * c0p) / (c0 * c0)) for cj, cjp in tbl]

    z_sum = mp.mpf(0)
    z_p = mp.mpf(0)
    z_q = mp.mpf(0)
    z_pq = mp.mpf(0)
    for j2 in range(0, j_max + 1):
        r2, r2p = vals[j2]
        d2 = mp.mpf(2 * j2 + 1)
        f2 = (r2 ** 32) / (d2 ** 31)
        f2p = (r2p * (r2 ** 31)) / (d2 ** 31)
        for j1 in range(0, 2 * j2 + 1):
            r1, r1p = vals[j1]
            d1 = mp.mpf(2 * j1 + 1)
            f1 = (r1 ** 8) / (d1 ** 7)
            f1p = (r1p * (r1 ** 7)) / (d1 ** 7)
            sgn = (-1) ** j1
            z_sum += sgn * f1 * f2
            z_p += sgn * f1p * f2
            z_q += sgn * f1 * f2p
            z_pq += sgn * f1p * f2p
    return z_pq / z_sum - (z_p / z_sum) * (z_q / z_sum)


def solve_and_bracket(fn, lo, hi):
    a, b = mp.mpf(lo), mp.mpf(hi)
    require(fn(a) < 0 and fn(b) > 0, f"Invalid initial bracket [{lo}, {hi}]")
    root = mp.findroot(fn, (a, b), solver="ridder", tol=mp.mpf("1e-60"))
    eps = mp.mpf("1e-50")
    require(fn(root - eps) < 0 and fn(root + eps) > 0, "Root sign bracket failed")
    return root


def run_self_test():
    """Verify archive-hash mismatch and 5e-21 SU(2) root perturbation are rejected even under -O."""
    mp.mp.dps = 80
    bad_hash_rejected = False
    try:
        verify_archive_hashes({"data/sigma_branch_in_z4.json": "0" * 64})
    except RuntimeError:
        bad_hash_rejected = True
    if not bad_hash_rejected:
        sys.stderr.write("SELF-TEST FAIL: bad archive SHA-256 was not rejected!\n")
        sys.exit(1)

    branch_data = json.loads((ROOT / "data" / "sigma_branch_in_z4.json").read_text())
    arch_su2 = mp.mpf(str(branch_data["su2_rp2_beta_star_F32"]))
    root_su2 = solve_and_bracket(lambda x: su2_sigma32_cov(x, n_max=120), "50.6", "50.7")
    perturbed = arch_su2 + mp.mpf("5e-21")
    pert_rejected = False
    try:
        require(abs(root_su2 - perturbed) < TOL_SU2, "SU(2) root outside tolerance")
    except RuntimeError:
        pert_rejected = True
    if not pert_rejected:
        sys.stderr.write("SELF-TEST FAIL: 5e-21 SU(2) perturbation was not rejected!\n")
        sys.exit(1)

    print(
        f"SELF-TEST PASS (__debug__={__debug__}): bad archive SHA-256 and 5e-21 SU(2) perturbation both rejected."
    )


def main():
    parser = argparse.ArgumentParser(description="Hardened Paper B 80-digit numerical crossing replay.")
    parser.add_argument("--self-test", action="store_true", help="Run archive-hash and perturbation controls.")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    mp.mp.dps = 80
    try:
        verify_archive_hashes()

        branch_data = json.loads((ROOT / "data" / "sigma_branch_in_z4.json").read_text())
        row18_data = json.loads(
            (ROOT / "archive" / "row18_ym3970_corrections_and_adams_scope.json").read_text()
        )

        arch_su2 = mp.mpf(str(branch_data["su2_rp2_beta_star_F32"]))
        arch_y3 = mp.mpf(row18_data["y3_so3_root"]["beta_star_50d"])
        arch_s40 = mp.mpf(row18_data["sigma_branch_so3_root"]["beta_star_50d"])

        root_su2 = solve_and_bracket(lambda x: su2_sigma32_cov(x, n_max=120), "50.6", "50.7")
        root_su2_hi = solve_and_bracket(lambda x: su2_sigma32_cov(x, n_max=160), "50.6", "50.7")
        require(abs(root_su2 - root_su2_hi) < TOL_TRUNC, "SU(2) truncation instability")
        diff_su2 = abs(root_su2 - arch_su2)
        require(diff_su2 < TOL_SU2, f"SU(2) root diff {diff_su2} >= {TOL_SU2}")
        require(f"{float(root_su2):.5f}" == "50.65798", "SU(2) 5-decimal table mismatch")

        root_y3 = solve_and_bracket(lambda x: so3_y3_cov(x, j_max=50), "2.6", "2.7")
        root_y3_hi = solve_and_bracket(lambda x: so3_y3_cov(x, j_max=70), "2.6", "2.7")
        require(abs(root_y3 - root_y3_hi) < TOL_TRUNC, "Y_3 truncation instability")
        diff_y3 = abs(root_y3 - arch_y3)
        require(diff_y3 < TOL_SO3, f"Y_3 root diff {diff_y3} >= {TOL_SO3}")
        require(f"{float(root_y3):.5f}" == "2.64153", "Y_3 5-decimal table mismatch")

        root_s40 = solve_and_bracket(lambda x: so3_sigma40_cov(x, j_max=25), "5.3", "5.5")
        root_s40_hi = solve_and_bracket(lambda x: so3_sigma40_cov(x, j_max=35), "5.3", "5.5")
        require(abs(root_s40 - root_s40_hi) < TOL_TRUNC, "Sigma_40 truncation instability")
        diff_s40 = abs(root_s40 - arch_s40)
        require(diff_s40 < TOL_SO3, f"Sigma_40 root diff {diff_s40} >= {TOL_SO3}")
        require(f"{float(root_s40):.5f}" == "5.38489", "Sigma_40 5-decimal table mismatch")

        print("Archive SHA-256 identity check: 2/2 OK")
        print(
            f"SU(2) Sigma_32 crossing: {mp.nstr(root_su2, 30)} (5-dec: {float(root_su2):.5f}, |Delta|={mp.nstr(diff_su2, 4)} < 1e-22)"
        )
        print(
            f"SO(3) Y_3 crossing:      {mp.nstr(root_y3, 30)} (5-dec: {float(root_y3):.5f}, |Delta|={mp.nstr(diff_y3, 4)} < 1e-47)"
        )
        print(
            f"SO(3) Sigma_40 crossing: {mp.nstr(root_s40, 30)} (5-dec: {float(root_s40):.5f}, |Delta|={mp.nstr(diff_s40, 4)} < 1e-47)"
        )
        print("PASS: Archive SHA-256 identity, numerical tolerances, and Section 8 table all verified.")
    except RuntimeError:
        sys.exit(1)


if __name__ == "__main__":
    main()
