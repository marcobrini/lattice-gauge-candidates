# Reproducing Paper C

Run these commands from this directory in a writable copy of the bundle. Tested with CPython 3.12+/3.13+,
`numpy >= 2.0` (tested 2.4.6), `mpmath >= 1.3.0` (tested 1.3.0), and one BLAS thread (e.g. inside a virtualenv:
`python3 -m venv .venv && .venv/bin/pip install numpy mpmath`). Legacy scripts under `scripts/ym1909/` and
`scripts/ym1925/` emit JSON verdicts (e.g. `all_ok`, `inertia_ok`, `kantorovich_ok`) while exiting `0`; the
canonical witness verifier `scripts/ym2000/replay_hardened.py` additionally supports `--require-cert` to exit
non-zero when `certificate_ok` is false, and enforces all runtime checks under both `python3` and `python3 -O`.
Note that `scripts/ym1909/suN_all_L.py` is bundled solely for the `closed_form` helper imported by `suN_allN.py`
and `suN_boot.py` (its standalone CLI docstring reflects an earlier `L^{-11/2}` stage).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum -c PINNED_SHA256SUMS
sha256sum -c LOCAL_DATA_SHA256SUMS
sha256sum -c HARDENED_SHA256SUMS
mkdir -p run verification/ym656 verification/ym1706 verification/ym1718 verification/ym2000
~~~

## Uniform and side-three radii

~~~sh
python3 scripts/ym1909/suN_allN.py 3 4 12 40 run/allN.json
python3 scripts/ym1909/suN_boot.py 60 3 30 run/boot.json
python3 scripts/ym1909/suN_boot.py 60 2,3,4,5,6,8,10 15,30,80,150,280,550,1000 run/table.json
python3 scripts/ym1909/suN_allN.py 9 10 12 40 run/reject_C9_10.json
python3 scripts/ym656/check.py
~~~

Run `scripts/ym656/check.py` and the inline Python checks of this guide without `-O`: they use `assert`, which `-O` removes. The first two files match row11_allN.json and row10_boot.json in archive/verification/ym4253/outputs/. The rank table is archived at archive/verification/ym1994/table.json. The N=2 table entry is a weaker check and the paper uses the universal coefficient there. The C=9/10 control returns all_ok false (with exit status 0), with (N,L)=(2,3) the failed case. Every comparison of that run passes for N >= 3 (compare archive/verification/ym1994/control_C9_10.json); this is the coefficient 9/(10 N^3) stated for N >= 3 in Theorem 1. The side-three script checks the exact rational inequalities and the elementary incidence census, then runs floating diagnostics for the gauge and the ordered-product formulas. Compare its rational fields with archive/verification/ym656/checks.json.

## Three-dimensional upper witnesses

`scripts/ym2000/replay_hardened.py` runs the canonical witness certificate. It computes the radius about the
rounded binary64 midpoint and the gamma constants with exact rational arithmetic followed by upward
rounding. It bounds symmetrization errors via `nextafter` and uses 120-bit `mpmath.iv` for the normalized
gauge and joint matrices and scalar Kantorovich bounds. The Gershgorin check zeroes the diagonal before
summing magnitudes and uncertainties. It steps from the binary64 `math.fsum` result toward positive
infinity under the stated binary64 rounding model. The `require(...)` checks stay active under `-O`.

~~~sh
D=verification/ym1925/irr_D3_L3_D.npy
A2=verification/ym1925/irr_D3_L4_A2.npy
B=verification/ym1925/irr_D3_L4_B.npy
python3 -B -O scripts/ym2000/replay_hardened.py --self-test
python3 -B -O scripts/ym2000/replay_hardened.py --require-cert "$D" run/hardened_D.json 0.0003
python3 -B -O scripts/ym2000/replay_hardened.py --require-cert "$A2" run/hardened_A2.json 0.0003
python3 -B -O scripts/ym2000/replay_hardened.py --require-cert "$B" run/hardened_4B.json 0.0003
python3 -B -O scripts/ym2000/enclosures.py "$D" "$A2" "$B"
python3 -B -O scripts/ym2000/replay_hardened.py --require-cert "$D" run/hardened_reject_delta.json 0.01  # expects exit 1
python3 -B -O - <<'PY'  # reproducible perturbed-seed negative control (verifier expects exit 1 and rejection JSON; wrapper exits 0)
import json, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
U = np.load("verification/ym1925/irr_D3_L3_D.npy").copy()
U[0, 0, 0, 0, 1] += 1e-5
with tempfile.TemporaryDirectory() as td:
    p = Path(td) / "perturbed_D.npy"
    out = Path(td) / "hardened_reject_perturbed.json"
    np.save(p, U)
    r = subprocess.run([sys.executable, "-B", "-O", "scripts/ym2000/replay_hardened.py", "--require-cert", str(p), str(out), "0.0003"])
    if r.returncode != 1:
        raise SystemExit(f"expected verifier exit 1, got {r.returncode}")
    if not out.is_file():
        raise SystemExit("verifier exited 1 without writing certificate JSON (check numpy/mpmath environment)")
    data = json.loads(out.read_text())
    if data.get("certificate_ok") is not False or data.get("grad_bound_ok") is not False:
        raise SystemExit(f"unexpected rejection JSON: certificate_ok={data.get('certificate_ok')}, grad_bound_ok={data.get('grad_bound_ok')}")
    shutil.copyfile(out, "run/hardened_reject_perturbed.json")
PY
~~~

Reference outputs are archived under `archive/verification/ym2000_hardened/` (covered by `HARDENED_SHA256SUMS`,
6 entries including `hardened_reject_perturbed.json`).
The `--self-test` checks exact-rational upper bounds for `gam_up(n)` (`n in (2,4,162,324,384,486,768,1152)` plus
domain errors), exact-rational center/radius enclosure of `[-2^-55,1]` and `[-1,2^-55]`, and that
`outward_gershgorin_radii` catches the unit-diagonal / `2^-55` off-diagonal cancellation case where binary64
`sum - diag` collapses to `0.0`. In the witness replays, the observed inner matrix dimensions `m` are
`81,162,243` for `D` and `192,384,576` for `A2` and `B`, giving `gam_up(2*m)` arguments
`162,324,486` and `384,768,1152` (all covered by `--self-test`).

`certificate_ok` is the conjunction of sign-separated inertia at both shifts, `grad_bound_ok` (`||g|| < 1e-14`),
`normQ_bound_ok` (`||Q|| < 1.000001`), `kantorovich_ok`, `fixed_radius_ok`, `transversality_ok` (`tr_shift > 0.04`),
and `irreducible_ok` (`irr_shift > 0.28`), matching Section 6 (`eq:seedbounds`). `maxangle_ub_certified` adds the
tighter a-posteriori allowance `4*||Q||*2*eta`, while `scripts/ym2000/enclosures.py` computes the conservative
Section 6 table action and angle intervals using the fixed-ball allowance `4*1.000001e-10` and `||g|| < 1e-14`,
`||Q||*R <= 1.000001e-10`, `||D^2 f|| <= 17` supplied by `replay_hardened.py`.
For the two manuscript witnesses (`D` and `B`), the outward verifier certifies
`certificate_ok: true` with `certified_critical_point_index` equal to `3` and `1`, smaller projected-Hessian
margins `> 0.001558` and `> 0.000571`, normalized joint-Gram lower bounds `> 0.09434` and `> 0.05662`
(`neg=0`), and gauge-Gram lower bounds `> 0.5660` and `> 0.3397` (`neg=0`). `A2` is an additional successful
test with index `5`. When any gate fails, `certificate_ok` is false and both `certified_critical_point_index`
and `maxangle_ub_certified` are `null`, while `matrix_inertia_neg`, `maxangle_float`, and
`maxangle_ub_conditional` remain available for diagnostics. Both `delta=0.01` and the perturbed-seed control
exit `1` under `--require-cert`.

The preserved historical scripts from the pinned Math revision remain runnable for provenance comparison:

~~~sh
python3 scripts/ym2000/replay_inflated.py "$D" run/inflated_D.json
python3 scripts/ym2000/replay_inflated.py "$A2" run/inflated_A2.json
python3 scripts/ym2000/replay_inflated.py "$B" run/inflated_4B.json
python3 scripts/ym2000/independent.py "$D" "$A2" "$B"
python3 scripts/ym1925/cert.py "$D" run/reject_delta.json 0.01
~~~

The two manuscript witnesses use D and B. The A2 file is the third seed from the archived audit run. The matching interval and finite-difference outputs are row13 through row15c in archive/verification/ym4253/outputs/. Compare inertia and the existence, transversality and irreducibility flags, as well as the separate angle and action enclosures in row14. Elapsed time and floating diagnostics can depend on the runtime. The last command should emit inertia_ok and kantorovich_ok both false, as in archive/verification/ym2000/negative_delta.json.

## Double flux on the side-three phase torus

The original replay regenerates dyadic trial vectors from centre eigensolves and applies the interval cover.

~~~sh
python3 scripts/ym1718/replay.py cert_alltorus_mv 36
~~~

Compare verification/ym1718/alltorus_mv_N36.json with archive/verification/ym4253/outputs/row16_alltorus_mv_N36.json and archive/verification/ym4261/outputs/item2a_alltorus_mv_N36.json. The non-timing fields match on the recorded runtime. The two individual upper endpoints and their sum are about −1.4225385037419323, 1.1837009169002604 and −0.2388375868416720. Replay on a different BLAS may choose different trials. The next command verifies the archived trial pairs directly, using the same interval formula and no numerical eigensolve. Each box row contains the integer numerator arrays a, br, bi in row-major box order, with a common denominator of 4096 and bounds in rational multiples of pi.

~~~sh
python3 - <<'PY'
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, 'scripts/ym1706')
import cert_alltorus_mv as certificate

bundle = json.loads(Path('archive/double_flux_N36_trials.json').read_text())
grid = bundle['grid']
den = bundle['denominator']
trials = bundle['trials']
assert grid == 36 and den == 4096 and len(trials) == grid**2

first_upper = []
second_upper = []
for (i, j), (a, br, bi) in zip(itertools.product(range(grid), repeat=2), trials):
    assert len(a) == 54 and any(a) and all(not n for n in a[0::3])
    assert len(br) == len(bi) == 9 and (any(br) or any(bi))
    assert all(type(n) is int for n in a + br + bi)
    lower = [Fraction(2*i, grid), Fraction(2*j, grid)]
    upper = [Fraction(2*(i+1), grid), Fraction(2*(j+1), grid)]
    first_upper.append(certificate.ub(certificate.Qdual, lower, upper, (a, certificate.iv.mpf(den))))
    second_upper.append(certificate.ub(certificate.Edual, lower, upper, (br, bi, den)))

first = max(first_upper)
second = max(second_upper)
archive = json.loads(Path('archive/verification/ym4253/outputs/row16_alltorus_mv_N36.json').read_text())
assert (str(first), str(second), str(first + second)) == (
    archive['sup_lambda2_upper'], archive['sup_mu_upper'], archive['sum_upper'])
assert first + second < certificate.iv.mpf('-0.2388375')
print('Fixed dyadic trials: all 1296 boxes verified without eigensolves.')
print('Sum of the upper bounds:', first + second)
PY
~~~

On the recorded runtime a full cover takes about four minutes. A 12-by-12 mean-value cover archived under item2b returns a positive upper bound, so it cannot certify instability. Item2c retains the original coarse direct-interval control.

## Central sheet

~~~sh
python3 scripts/ym2123/seam_check.py > run/seam_check.json
cmp run/seam_check.json archive/verification/ym4253/outputs/row09_seam_check.json
~~~

The exact Fraction table at L=3 confirms five negative modes per colour. Larger-size counts and the quadrature for the limit are numerical illustrations. The exact index criterion and limit are proved in the article.

## Provenance

PINNED_SHA256SUMS covers the inherited scripts, inputs, and historical outputs. Paths under archive/verification/ match their original relative paths under verification/. LOCAL_DATA_SHA256SUMS covers the fixed dyadic trial pairs captured from a rerun whose decisive interval strings matched the archives.
