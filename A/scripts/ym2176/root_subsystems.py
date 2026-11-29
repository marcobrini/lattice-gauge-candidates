"""Exhaust all symmetric addition-closed subsets of the twelve G2 roots.

Hardened verifier:
  - Uses explicit failure branches (never Python `assert`), safe under `python3 -O`.
  - Explicitly verifies exact count (12 closed symmetric subsets) and exact
    (semisimple_dim, center_dim) signature list.
  - Never overwrites the immutable archived baseline in
    `verification/ym2176/root_subsystems.json`; compares byte-for-byte against it
    (and optionally creates `--out PATH` exclusively).
  - Supports `--self-test` verifying that a corrupted root-subset filter fails
    with exit code 1 under both normal and `-O` execution.
"""
import argparse
import json
import sys
from pathlib import Path


EXPECTED_COUNT = 12
EXPECTED_PAIRS = [(0, 2), (3, 1), (6, 0), (8, 0), (14, 0)]


def fail(msg):
    sys.stderr.write(f"FAIL: {msg}\n")
    raise RuntimeError(msg)


def enumerate_closed_subsets(apply_closure_filter=True):
    positive = [(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (3, 2)]
    neg = lambda a: (-a[0], -a[1])
    roots = set(positive) | {neg(a) for a in positive}
    if len(roots) != 12:
        fail(f"expected 12 G2 roots, got {len(roots)}")
    out = []
    for mask in range(64):
        chosen = [a for i, a in enumerate(positive) if (mask >> i) & 1]
        S = set(chosen) | {neg(a) for a in chosen}
        if apply_closure_filter and any(
            (a[0] + b[0], a[1] + b[1]) in roots - S for a in S for b in S
        ):
            continue
        rank = 0 if not chosen else 1 if len(chosen) == 1 else 2
        n = len(S)
        if (rank, n) not in [(0, 0), (1, 2), (2, 4), (2, 6), (2, 12)]:
            fail(f"unexpected closed subset (rank={rank}, n={n}) for S={sorted(S)}")
        if n == 6 and not all(2 * a * a - 6 * a * b + 6 * b * b == 6 for a, b in S):
            fail(f"6-root subset is not all long roots: {sorted(S)}")
        out.append(
            dict(
                roots=sorted(S),
                rank=rank,
                semisimple_dim=n + rank,
                center_dim=2 - rank,
            )
        )
    if len(out) != EXPECTED_COUNT:
        fail(f"closed symmetric subset count {len(out)} != {EXPECTED_COUNT}")
    pairs = sorted({(r["semisimple_dim"], r["center_dim"]) for r in out})
    if pairs != EXPECTED_PAIRS:
        fail(f"(semisimple_dim, center_dim) pairs {pairs} != {EXPECTED_PAIRS}")
    return out, pairs


def run_self_test():
    """Confirm that disabling the closure filter fails cleanly even under -O."""
    rejected = False
    try:
        enumerate_closed_subsets(apply_closure_filter=False)
    except RuntimeError:
        rejected = True
    if not rejected:
        sys.stderr.write("SELF-TEST FAIL: unfiltered root enumeration was not rejected!\n")
        sys.exit(1)
    print(f"SELF-TEST PASS (__debug__={__debug__}): corrupted root filter cleanly rejected.")


def main():
    parser = argparse.ArgumentParser(description="Hardened Paper A G2 root-subsystem verifier.")
    parser.add_argument("--out", type=Path, help="Create JSON at a new path. Existing destinations are refused.")
    parser.add_argument("--self-test", action="store_true", help="Run negative mutation control and exit.")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    try:
        out, pairs = enumerate_closed_subsets(apply_closure_filter=True)
        rendered = (json.dumps(out, indent=2) + "\n").encode("utf-8")
        ref_dir = (Path(__file__).resolve().parents[2] / "verification" / "ym2176").resolve()
        ref_path = ref_dir / "root_subsystems.json"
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

        print("PASS", len(out), "closed symmetric subsets;", pairs, "(byte-match to immutable baseline)")
    except RuntimeError:
        sys.exit(1)


if __name__ == "__main__":
    main()
