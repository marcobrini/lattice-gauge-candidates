# Paper D verification gate and numerical illustrations

## Discriminating pass/fail verification gate (canonical)

The six legacy Python files under `scripts/` are preserved byte for byte from the project's research repository (commit
`66053cfc90c1ff7fb2dbe2ed580c5f04a0a1bc53`) as exploratory diagnostic illustrations: they print floating-point
diagnostics at \(\beta=1\) and exit `0` without imposing pass/fail thresholds (note also that
`parity_witness.py` assumes at most two odd torus sides, `nodd <= 2`, matching Theorem 2(b)).

For discriminating pass/fail verification alongside those unmodified scripts, run `verify_illustrations.py`
from this directory (tested on CPython 3.12+/3.13+ with `numpy >= 2.0`, using explicit runtime checks with
no bare `assert`, active under both `python3` and `python3 -O`):

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum -c SHA256SUMS
python3 -B -O verify_illustrations.py --self-test
python3 -B -O verify_illustrations.py
~~~

`verify_illustrations.py` checks:
1. Two-sided face remainder semidefiniteness (`3I - C/2 +/- Q >= 0`) and single-plaquette center-negation
   identities across 2,000 random plaquettes;
2. Full-lattice center negation on `2^4`: checks `tau_p = -1` on every plaquette, probe residual
   `max |H_off(tau U)x + H_off(U)x| <= 1e-12` on one Gaussian vector for each of three seeded SU(2) fields,
   and Lanczos Ritz estimates with a 150-step cap matching `-14` for `W` and `+14` for `tau W` within `1e-9`;
3. Explicit `+14*beta` parity witnesses on all five torus shapes (`2^4`, `3x2^3`, `3x3x2x2`, `5x3x2x4`, and
   `3x5x4x2`; residual `< 1e-11`, `lambda_max = 14`);
4. Exact Python `Fraction` rational series enclosure of `\beta_c \in (0.2165092513, 0.2165092514)` for
   Proposition `prop:ceiling` (requiring only the Python standard library);
5. `--self-test` negative controls verifying non-zero rejection of an inverted closing corner twist (`-R`),
   a broken center-negation field `tau`, and a mutated parity witness.

## Preserved exploratory illustration scripts

Run from this directory (recorded run used Python 3.12.3 and NumPy 2.4.4):

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 scripts/ym1926/corner_two_sided.py
python3 scripts/ym1926/negation_check.py
python3 scripts/ym1930/parity_witness.py 2 2 2 2
python3 scripts/ym1930/parity_witness.py 3 2 2 2
python3 scripts/ym1930/parity_witness.py 3 3 2 2
python3 scripts/ym1930/parity_witness.py 5 3 2 4
python3 scripts/ym1930/parity_witness.py 3 5 4 2
~~~

The pinned earlier outputs are in [archive/](archive/). The new stdout files are
[corner.txt](outputs/corner.txt), [negation.txt](outputs/negation.txt), and [parity.txt](outputs/parity.txt).
The corner and negation outputs match the archived text. Both lines of the archived
\(3\times3\times2\times2\) check appear in the new parity output. Residuals for all five
explicit fields are zero in the reported floating-point calculations. Printed eigenvalue
residuals can vary slightly between environments.
