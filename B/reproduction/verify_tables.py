"""Check that the coordinate tables printed in the article equal the bundled data.

Parses the two tables of squares (x; mu nu) from ../paper.tex and compares the
resulting sets of unit squares with data/rp2_in_z4.json (32 squares) and
data/sigma_branch_in_z4.json (the eight squares of the disk and the same 32).
Uses explicit failure checks (no bare `assert`), so it is enforced under -O.
Standard library only.
"""

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent / "paper.tex"
DATA = HERE / "data"


def require(cond, msg):
    if not cond:
        sys.stderr.write(f"FAIL: {msg}\n")
        sys.exit(1)


def square(base, mu, nu):
    """Vertex set of the unit square at `base` in directions mu < nu (1-based)."""
    corners = []
    for a in (0, 1):
        for b in (0, 1):
            v = list(base)
            v[mu - 1] += a
            v[nu - 1] += b
            corners.append(tuple(v))
    return frozenset(corners)


def table_squares(tex, label):
    """Squares of the tabular whose caption carries \\label{label}."""
    end = tex.index("\\label{" + label + "}")
    start = tex.rindex("\\begin{tabular}", 0, end)
    body = tex[start:tex.index("\\end{tabular}", start)]
    squares, plane = [], None
    for row in body.split("\\\\"):
        cells = row.split("&")
        if len(cells) != 2:
            continue
        head = re.search(r"\$(\d)(\d)\$", cells[0])
        if head:
            plane = (int(head.group(1)), int(head.group(2)))
        points = re.findall(r"\((-?\d+),(-?\d+),(-?\d+),(-?\d+)\)", cells[1])
        if not points:
            continue
        require(plane is not None, f"{label}: base points before any plane label")
        for pt in points:
            squares.append(square(tuple(int(c) for c in pt), *plane))
    return squares


def data_squares(plaquettes):
    out = []
    for quad in plaquettes:
        verts = frozenset(tuple(v) for v in quad)
        require(len(verts) == 4, "a data plaquette does not have four distinct vertices")
        out.append(verts)
    return out


def main():
    tex = PAPER.read_text(encoding="utf-8")
    t32 = table_squares(tex, "tab:sigma32")
    t8 = table_squares(tex, "tab:sigma8")
    require(len(t32) == 32 and len(set(t32)) == 32, f"Table sigma32 has {len(t32)} squares, {len(set(t32))} distinct")
    require(len(t8) == 8 and len(set(t8)) == 8, f"Table sigma8 has {len(t8)} squares, {len(set(t8))} distinct")

    rp2 = json.loads((DATA / "rp2_in_z4.json").read_text())
    branch = json.loads((DATA / "sigma_branch_in_z4.json").read_text())["sigma_branch_in_z4"]
    d32 = data_squares(rp2["plaquettes"])
    d8 = data_squares(branch["Sigma_1_plaquettes"])
    d32b = data_squares(branch["Sigma_2_plaquettes"])

    require(set(t32) == set(d32), "Table sigma32 differs from data/rp2_in_z4.json")
    require(set(t32) == set(d32b), "Table sigma32 differs from Sigma_2_plaquettes in data/sigma_branch_in_z4.json")
    require(set(t8) == set(d8), "Table sigma8 differs from Sigma_1_plaquettes in data/sigma_branch_in_z4.json")
    require(not (set(t8) & set(t32)), "the two tables share a square")
    print("PASS: the 32 and 8 squares printed in the article equal the bundled coordinate data.")


if __name__ == "__main__":
    if "--self-test" in sys.argv[1:]:
        base = (1, 0, 0, 0)
        require(square(base, 1, 2) == frozenset({(1, 0, 0, 0), (2, 0, 0, 0), (1, 1, 0, 0), (2, 1, 0, 0)}),
                "square() self-test")
        require(square(base, 1, 2) != square(base, 1, 3), "square() distinguishes planes")
        print("SELF-TEST PASS")
    else:
        main()
