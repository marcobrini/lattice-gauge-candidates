"""Independent integer check of the seam quartic's exact primitive; no project imports.

Hardened verifier:
  - Uses explicit failure branches (never Python `assert`), so checks cannot be
    stripped under `python3 -O` or `PYTHONOPTIMIZE=1`.
  - Never overwrites the immutable archived baseline in
    `verification/ym2176/exact_cochains.json`; instead compares the freshly
    computed JSON byte-for-byte against the archived baseline (and optionally
    creates `--out PATH` exclusively).
  - Explicitly verifies exact aggregate counts (7,583 integer curl identities,
    185 wrong-factor rejections across all 6 lattices) and all margins for d=3..12.
  - Supports `--self-test` verifying that mutating corner target L^2 -> L fails
    with a nonzero exit code under both normal and `-O` execution.
"""
import argparse
import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path


EXPECTED_IDENTITIES = 7583
EXPECTED_WRONG_REJECTIONS = 185


def fail(msg):
    sys.stderr.write(f"FAIL: {msg}\n")
    raise RuntimeError(msg)


def check(d, L, corner_factor=None):
    if corner_factor is None:
        corner_factor = L * L
    vertices = list(itertools.product(range(L), repeat=d))
    pairs = list(itertools.combinations(range(d), 2))

    def step(x, mu):
        return x[:mu] + ((x[mu] + 1) % L,) + x[mu + 1 :]

    tree = [
        (x, mu)
        for x in vertices
        for mu in range(d)
        if x[mu] != L - 1 and all(x[nu] == 0 for nu in range(mu + 1, d))
    ]
    if len(tree) != L ** d - 1:
        fail(f"comb tree size mismatch for (d={d}, L={L}): {len(tree)} != {L**d - 1}")
    checks = 0
    bad = 0
    expected_corners = len(pairs) * (L ** (d - 2))
    for mu, nu in pairs:
        # B_nu = -x_mu * r_nu, B_mu = x_nu; dB = r_mu * r_nu - 1.
        B = {
            (x, k): (
                -x[mu] * L * (x[nu] == L - 1)
                if k == nu
                else x[nu] if k == mu else 0
            )
            for x in vertices
            for k in range(d)
        }
        # Subtract a tree potential, preserving dB and making all tree links zero.
        adjacency = {x: [] for x in vertices}
        for x, k in tree:
            y = step(x, k)
            adjacency[x].append((y, B[x, k]))
            adjacency[y].append((x, -B[x, k]))
        phi = {vertices[0]: 0}
        todo = [vertices[0]]
        while todo:
            x = todo.pop()
            for y, value in adjacency[x]:
                if y not in phi:
                    phi[y] = phi[x] + value
                    todo.append(y)
        if len(phi) != L ** d:
            fail(f"tree potential did not span all vertices for (d={d}, L={L})")
        W = {(x, k): value - phi[step(x, k)] + phi[x] for (x, k), value in B.items()}
        if not all(W[e] == 0 for e in tree):
            fail(f"tree-gauge vanishing failed for (d={d}, L={L})")
        for x in vertices:
            for i, j in pairs:
                curl = W[x, i] + W[step(x, i), j] - W[step(x, j), i] - W[x, j]
                is_corner = (x[mu] == L - 1) and (x[nu] == L - 1)
                target = (corner_factor * is_corner - 1) if (i, j) == (mu, nu) else 0
                if curl != target:
                    fail(
                        f"curl mismatch at d={d}, L={L}, pair={(mu,nu)}, x={x}, plane={(i,j)}: "
                        f"got {curl}, expected {target}"
                    )
                checks += 1
                wrong = (L * is_corner - 1) if (i, j) == (mu, nu) else 0
                if curl != wrong:
                    bad += 1
    if bad != expected_corners:
        fail(
            f"wrong-corner rejection count mismatch for (d={d}, L={L}): "
            f"got {bad}, expected {expected_corners}"
        )
    return dict(d=d, L=L, integer_curl_checks=checks, wrong_corner_factor_rejections=bad)


def margins(d):
    # Normal rank/2 + quartic semisimple dimension/4 - reference exponent.
    # V cancels: use any V for the integer formula.
    V = 2 ** d
    ref = 7 * (d - 1) * (V - 1) + F(7 * d, 2)
    result = {}
    for name, h, s, growth, logs in [
        ("G2", 14, 14, 0, 0),
        ("SU3", 8, 8, 2, 0),
        ("SO4", 6, 6, 2 if d == 3 else 0, 2 if d == 4 else 0),
        ("U2", 4, 3, 1 if d == 3 else 0, 1 if d == 4 else 0),
        ("T", 2, 0, 0, 0),
        ("N", 0, 0, 0, 0),
    ]:
        margin = F((d - 1) * (14 * V - h), 2) + F(d * s - growth, 4) - ref
        if margin < 0 or (margin == 0) != (name == "G2"):
            fail(f"invalid margin for d={d}, stratum={name}: {margin}")
        if name != "G2":
            if margin < F(3 * d - 7, 2):
                fail(f"margin below (3d-7)/2 for d={d}, stratum={name}: {margin}")
            if logs and not (margin > F(3 * d - 7, 2)):
                fail(f"logarithmic stratum lacks strict slack for d={d}, stratum={name}")
        result[name] = dict(margin=str(margin), log_power=logs)
    return result


def run_self_test():
    """Confirm that mutating the corner factor L^2 -> L raises RuntimeError even under -O."""
    rejected = False
    try:
        check(3, 2, corner_factor=2)
    except RuntimeError:
        rejected = True
    if not rejected:
        sys.stderr.write("SELF-TEST FAIL: mutated corner factor L^2 -> L was not rejected!\n")
        sys.exit(1)
    print(f"SELF-TEST PASS (__debug__={__debug__}): mutated corner factor L^2 -> L cleanly rejected.")


def main():
    parser = argparse.ArgumentParser(description="Hardened Paper A exact cochain and margin verifier.")
    parser.add_argument("--out", type=Path, help="Create JSON at a new path. Existing destinations are refused.")
    parser.add_argument("--self-test", action="store_true", help="Run negative mutation control and exit.")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    try:
        cochains = [check(d, L) for d, L in [(3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]]
        total_checks = sum(row["integer_curl_checks"] for row in cochains)
        total_bad = sum(row["wrong_corner_factor_rejections"] for row in cochains)
        if total_checks != EXPECTED_IDENTITIES:
            fail(f"total identities {total_checks} != {EXPECTED_IDENTITIES}")
        if total_bad != EXPECTED_WRONG_REJECTIONS:
            fail(f"total wrong-factor rejections {total_bad} != {EXPECTED_WRONG_REJECTIONS}")

        out = dict(
            cochains=cochains,
            margins={str(d): margins(d) for d in range(3, 13)},
        )
        rendered = (json.dumps(out, indent=2) + "\n").encode("utf-8")

        # Compare byte-for-byte against the immutable archived reference JSON without overwriting it.
        ref_dir = (Path(__file__).resolve().parents[2] / "verification" / "ym2176").resolve()
        ref_path = ref_dir / "exact_cochains.json"
        if not ref_path.is_file():
            fail(f"immutable reference baseline missing: {ref_path}")
        expected = ref_path.read_bytes()
        if rendered != expected:
            fail(f"regenerated JSON differs from immutable baseline {ref_path}")

        if args.out is not None:
            resolved_out = args.out.resolve()
            if resolved_out == ref_dir or ref_dir in resolved_out.parents:
                fail(f"refusing to write inside immutable reference directory {ref_dir}: {args.out}")
            try:
                args.out.parent.mkdir(parents=True, exist_ok=True)
                with args.out.open("xb") as stream:
                    stream.write(rendered)
            except FileExistsError:
                fail(f"output already exists: {args.out}. Choose a new path.")
            except OSError as error:
                fail(f"cannot write output {args.out}: {error}")

        print(json.dumps(out))
        print(
            f"PASS: exact cochains ({total_checks} identities, {total_bad} wrong-factor rejections), "
            f"tree correction, margins (d=3..12), byte-match to immutable baseline."
        )
    except RuntimeError:
        sys.exit(1)


if __name__ == "__main__":
    main()
