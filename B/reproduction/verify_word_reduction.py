"""Apply the Haar word reductions to the bundled plaquette data.

Hardened v3 verifier: uses explicit failure checks (no bare Python `assert`),
so all word-reduction checks remain enforced under `python3 -O`.
"""

import json
import random
import sys
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"


def require(cond, msg):
    if not cond:
        sys.stderr.write(f"FAIL: {msg}\n")
        sys.exit(1)


def inverse(word):
    return [(link, -sign) for link, sign in reversed(word)]


def rotate(word, offset):
    return word[offset:] + word[:offset]


def reduce_words(words, keep=frozenset(), seed=0):
    """Return the indicator parity, dimension exponent, and unintegrated words."""
    words = [list(word) for word in words]
    power = parity = 0
    rng = random.Random(seed)
    while True:
        letters = sorted({link for word in words for link, _ in word if link not in keep})
        if not letters:
            break

        link = rng.choice(letters)
        occurrences = [
            (i, k) for i, word in enumerate(words)
            for k, (letter, _) in enumerate(word) if letter == link
        ]
        require(len(occurrences) == 2, f"link {link} occurred {len(occurrences)} times (expected 2)")
        (i, k), (j, l) = occurrences
        first = rotate(words[i], k)
        power -= 1

        if i != j:
            second = rotate(words[j], l)
            if first[0][1] == second[0][1]:
                second = inverse(second)
                second = rotate(second, second.index((link, -first[0][1])))
            if first[0][1] == -1:
                first, second = second, first
            words = [word for n, word in enumerate(words) if n not in (i, j)]
            words.append(first[1:] + second[1:])
        else:
            other = next(t for t in range(1, len(first)) if first[t][0] == link)
            a, b = first[1:other], first[other + 1 :]
            words.pop(i)
            if first[0][1] != first[other][1]:
                words.extend([a, b])
            else:
                words.append(a + inverse(b))
                parity ^= 1

    remaining = [word for word in words if word]
    return parity, power + len(words) - len(remaining), remaining


def faces_from(plaquettes):
    words = []
    for face in plaquettes:
        vertices = [tuple(v) for v in face]
        words.append([
            ((min(a, b), max(a, b)), 1 if a < b else -1)
            for a, b in zip(vertices, vertices[1:] + vertices[:1])
        ])
    return words


def cube_faces():
    faces = []
    for axis in range(3):
        for value in (0, 1):
            face = []
            for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)):
                vertex = [a, b]
                vertex.insert(axis, value)
                face.append(vertex)
            faces.append(face)
    return faces


def same_cyclic_word(first, second):
    return len(first) == len(second) and any(
        first == rotate(candidate, i)
        for candidate in (second, inverse(second))
        for i in range(len(candidate))
    )


def main():
    surface = faces_from(json.loads((DATA / "rp2_in_z4.json").read_text())["plaquettes"])
    branch = json.loads((DATA / "sigma_branch_in_z4.json").read_text())["sigma_branch_in_z4"]
    disk = faces_from(branch["Sigma_1_plaquettes"])
    core = frozenset(tuple(sorted((tuple(a), tuple(b)))) for a, b in branch["core_edges"])
    cube = faces_from(cube_faces())

    for seed in range(5):
        require(reduce_words(cube, seed=seed) == (0, -4, []), f"cube reduction mismatch (seed={seed})")
        require(reduce_words(surface, seed=seed) == (1, -31, []), f"Sigma32 reduction mismatch (seed={seed})")
        parity_disk, power_disk, disk_words = reduce_words(disk, core, seed=seed)
        parity_cut, power_cut, cut_words = reduce_words(surface, core, seed=seed)
        require((parity_disk, power_disk, len(disk_words)) == (0, -7, 1), f"disk reduction mismatch (seed={seed})")
        require((parity_cut, power_cut, len(cut_words)) == (0, -31, 1), f"cut reduction mismatch (seed={seed})")
        boundary = disk_words[0]
        require(len(boundary) == 6 and {link for link, _ in boundary} == core, "disk boundary != core")
        directed = [link if sign == 1 else link[::-1] for link, sign in boundary]
        require(
            all(end == following[0] for (_, end), following in zip(directed, directed[1:] + directed[:1])),
            "disk boundary not closed cycle",
        )
        require(same_cyclic_word(cut_words[0], boundary + boundary), "cut boundary != W^2")
        print(f"Order {seed}: cube d^-4, Sigma32 nu*d^-31, disk d^-7 chi(W), cut d^-31 chi(W^2)")


if __name__ == "__main__":
    main()
