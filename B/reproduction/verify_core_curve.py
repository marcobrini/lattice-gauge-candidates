"""Exact incidence and cut checks from the bundled integer coordinates.

Hardened v3 verifier: uses explicit failure checks (no bare Python `assert`),
so all topological checks remain enforced under `python3 -O`.
"""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"
CORE_VERTICES = (
    (2, 0, 0, 0),
    (3, 0, 0, 0),
    (3, 0, 1, 0),
    (3, 0, 2, 0),
    (2, 0, 2, 0),
    (2, 0, 1, 0),
)


def require(cond, msg):
    if not cond:
        sys.stderr.write(f"FAIL: {msg}\n")
        sys.exit(1)


def cycle_edges(vertices):
    return list(zip(vertices, vertices[1:] + vertices[:1]))


def link_key(a, b):
    return tuple(sorted((a, b)))


def load_faces(plaquettes):
    return [tuple(tuple(v) for v in face) for face in plaquettes]


def incidences(faces):
    require(len({frozenset(face) for face in faces}) == len(faces), "duplicate faces")
    edges = defaultdict(list)
    links = defaultdict(lambda: defaultdict(list))
    for face_index, face in enumerate(faces):
        require(len(face) == len(set(face)) == 4, f"face {face_index} not 4 distinct vertices")
        require(
            all(len(v) == 4 and type(x) is int for v in face for x in v),
            f"face {face_index} non-integer 4D vertex",
        )
        coordinates = [set(axis) for axis in zip(*face)]
        require(sorted(map(len, coordinates)) == [1, 1, 2, 2], f"face {face_index} not axis-aligned square")
        for a, b in cycle_edges(face):
            require(sum(abs(x - y) for x, y in zip(a, b)) == 1, f"face {face_index} non-unit edge")
            edges[link_key(a, b)].append((face_index, 1 if a < b else -1))
        for i, vertex in enumerate(face):
            before = link_key(vertex, face[i - 1])
            after = link_key(vertex, face[(i + 1) % len(face)])
            links[vertex][before].append(after)
            links[vertex][after].append(before)
    return edges, links


def components(neighbors):
    unvisited = set(neighbors)
    count = 0
    while unvisited:
        count += 1
        pending = [unvisited.pop()]
        while pending:
            for neighbor in neighbors[pending.pop()]:
                if neighbor in unvisited:
                    unvisited.remove(neighbor)
                    pending.append(neighbor)
    return count


def check_cut(faces, edges, links, core):
    dual = defaultdict(list)
    for edge, ((i, si), (j, sj)) in edges.items():
        if edge not in core:
            dual[i].append((j, -si * sj))
            dual[j].append((i, -si * sj))

    orientation = {0: 1}
    pending = [0]
    while pending:
        i = pending.pop()
        for j, relative_sign in dual[i]:
            sign = orientation[i] * relative_sign
            if j in orientation:
                require(orientation[j] == sign, "inconsistent orientation off core curve C")
            else:
                orientation[j] = sign
                pending.append(j)
    require(len(orientation) == len(faces) == 32, "cut dual graph did not reach all 32 faces")

    boundary_signs = []
    for a, b in cycle_edges(CORE_VERTICES):
        (i, si), (j, sj) = edges[link_key(a, b)]
        require(orientation[i] * si == orientation[j] * sj, "core curve not one-sided")
        boundary_signs.append(orientation[i] * si * (1 if a < b else -1))
    require(len(set(boundary_signs)) == 1, "cut boundary does not traverse C coherently")

    cut_vertices = 0
    for vertex, link in links.items():
        face_fan = {i: set() for edge in link for i, _ in edges[edge]}
        for edge in link:
            if edge not in core:
                (i, _), (j, _) = edges[edge]
                face_fan[i].add(j)
                face_fan[j].add(i)
        fans = components(face_fan)
        require(fans == (2 if vertex in CORE_VERTICES else 1), f"unexpected fan count at {vertex}")
        cut_vertices += fans

    cut_edges = len(edges) + len(core)
    require((len(faces), cut_edges, cut_vertices) == (32, 70, 39), "cut (F,E,V) mismatch")
    require(cut_vertices - cut_edges + len(faces) == 1, "cut Euler characteristic != 1")
    print("Cut: (F, E, V) = (32, 70, 39), chi = 1")
    print("Cut: 32 faces reached, compatible orientations off C, both copies follow C together")


def main():
    rp2 = json.loads((DATA / "rp2_in_z4.json").read_text())
    branch = json.loads((DATA / "sigma_branch_in_z4.json").read_text())["sigma_branch_in_z4"]
    surface = load_faces(rp2["plaquettes"])
    disk = load_faces(branch["Sigma_1_plaquettes"])
    require(
        {frozenset(face) for face in surface}
        == {frozenset(face) for face in load_faces(branch["Sigma_2_plaquettes"])},
        "Sigma_32 mismatch between rp2_in_z4.json and sigma_branch_in_z4.json",
    )

    core = {link_key(a, b) for a, b in cycle_edges(CORE_VERTICES)}
    require(len(core) == 6, "core curve does not have 6 edges")
    require(
        core == {link_key(tuple(a), tuple(b)) for a, b in branch["core_edges"]},
        "core_edges mismatch",
    )

    surface_edges, surface_links = incidences(surface)
    require((len(surface), len(surface_edges), len(surface_links)) == (32, 64, 33), "Sigma32 (F,E,V) mismatch")
    require(all(len(faces) == 2 for faces in surface_edges.values()), "Sigma32 not closed")
    require(
        all(
            components(link) == 1 and all(len(adjacent) == 2 for adjacent in link.values())
            for link in surface_links.values()
        ),
        "Sigma32 vertex link not a single circle",
    )
    require(core <= set(surface_edges), "core not subset of Sigma32 edges")
    print("Sigma32: (F, E, V) = (32, 64, 33), 64 degree-two edges, cyclic vertex links")
    check_cut(surface, surface_edges, surface_links, core)

    disk_edges, disk_links = incidences(disk)
    require((len(disk), len(disk_edges), len(disk_links)) == (8, 19, 12), "Sigma8 (F,E,V) mismatch")
    require({edge for edge, faces in disk_edges.items() if len(faces) == 1} == core, "Sigma8 boundary != C")
    require(set(surface_edges) & set(disk_edges) == core, "Sigma32 cap Sigma8 edges != C")
    require(set(surface_links) & set(disk_links) == set(CORE_VERTICES), "Sigma32 cap Sigma8 vertices != C")

    boundary_intervals = 0
    interior_circles = 0
    for vertex, link in disk_links.items():
        require(components(link) == 1, f"disconnected link in Sigma8 at {vertex}")
        degs = Counter(len(adjacent) for adjacent in link.values())
        if vertex in CORE_VERTICES:
            require(degs[1] == 2 and set(degs) <= {1, 2}, f"boundary link not interval at {vertex}")
            boundary_intervals += 1
        else:
            require(set(degs) == {2}, f"interior link not circle at {vertex}")
            interior_circles += 1
    require((boundary_intervals, interior_circles) == (6, 6), "Sigma8 vertex-link count mismatch")
    print("Sigma8: (F, E, V) = (8, 19, 12), 6 boundary interval links on C, 6 interior circle links")

    union_edges, union_links = incidences(surface + disk)
    require((len(surface + disk), len(union_edges), len(union_links)) == (40, 77, 39), "Sigma40 (F,E,V) mismatch")
    require(Counter(len(faces) for faces in union_edges.values()) == {2: 71, 3: 6}, "Sigma40 edge degree distribution mismatch")
    require({edge for edge, faces in union_edges.items() if len(faces) == 3} == core, "Sigma40 degree-3 edges != C")
    require(all(components(link) == 1 for link in union_links.values()), "disconnected vertex link in Sigma40")
    print("Sigma40: (F, E, V) = (40, 77, 39), 71 degree-two edges, 6 degree-three edges")


if __name__ == "__main__":
    main()
