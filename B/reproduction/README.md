# Exact and numerical checks for Paper B

Use Python 3 (tested on CPython 3.12+/3.13+ under both normal and `-O` modes; all scripts use explicit
runtime checks with no bare `assert`). The table check and the two exact-combinatorics scripts
(`verify_tables.py`, `verify_core_curve.py`, `verify_word_reduction.py`) use only the Python standard library; `verify_numerics.py` requires
`mpmath >= 1.3.0` (tested with `mpmath 1.3.0`). All scripts locate their data relative to their own files.
From the Paper B directory, run

    python3 -B reproduction/verify_tables.py
    python3 -B reproduction/verify_core_curve.py
    python3 -B reproduction/verify_word_reduction.py
    python3 -B reproduction/verify_numerics.py --self-test
    python3 -B reproduction/verify_numerics.py
    (cd reproduction && sha256sum -c SHA256SUMS)

`verify_tables.py` parses the two coordinate tables from `paper.tex` (one directory up) and checks that
the 32 and 8 squares printed in the article equal the bundled JSON data.

`verify_core_curve.py` checks that the listed cells are unit squares, verifies the surface vertex links
of \(\Sigma_{32}\) (33 circles) and \(\Sigma_8\) (six boundary intervals on \(C\) and six interior circles),
propagates face orientations off the six-link curve, splits the face fans at the cut vertices, and verifies
the boundary and edge degrees of the union. The disk conclusion then follows from the topological argument
in the paper.

`verify_word_reduction.py` applies the three word rules of Section 2 of the paper with bundle-relative data and explicit checks
of its outputs for seeds 0 through 4. The closed cube yields `d^-4` and the closed 32-square surface
`nu*d^-31`. With the six core letters retained, the eight-square disk and the cut surface yield
`d^-7 chi(W)` and `d^-31 chi(W^2)`. Equality of the boundary words is checked up to cyclic permutation
and inversion. Both scripts check exact finite data.

`verify_numerics.py` first verifies SHA-256 byte identity of both archived JSON outputs
(`data/sigma_branch_in_z4.json` and `archive/row18_ym3970_corrections_and_adams_scope.json`), then
independently evaluates the distinct-coupling covariances on the equal-coupling diagonal directly from
rendered equations (15), (20), and (21) (`eq:su2Z`, `eq:Y3Z`, `eq:Z40`) of Paper B in 80-digit `mpmath`
arithmetic. It checks sign brackets, truncation stability, the rounded 5-decimal entries of Section 8
(`50.65798`, `2.64153`, `5.38489`), and explicit numerical agreement against the archived fields
(`|\Delta| < 10^{-22}` for `su2_rp2_beta_star_F32`, observed `4.31e-23`; `|\Delta| < 10^{-47}` for
`y3_so3_root` and `sigma_branch_so3_root`, observed `6.30e-51` and `2.37e-50`). Its `--self-test` mode
verifies non-zero rejection of an altered archive SHA-256 and a `5e-21` $\mathrm{SU}(2)$ root perturbation
under both `python3` and `python3 -O`. These are numerical root estimates from truncated series, not
certified global sign intervals or uniqueness proofs. The proofs of the small-coupling signs are analytic
in the article.
