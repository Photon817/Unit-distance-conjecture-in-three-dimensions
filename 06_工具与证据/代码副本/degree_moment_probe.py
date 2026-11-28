#!/usr/bin/env python3
"""Degree-second-moment / circle-incidence probe for the 3D unit distance project.

Scope: L1/L2 (integer lattice, full cubic box). All counting is exact integer
arithmetic; no floating point is used to decide adjacency.

What it checks
--------------
1. U_B(N) = sum_v prod_i (B - |v_i|) over undirected representations of N,
   versus direct degree summation;  both must agree exactly.
2. sum_p d(p)^2 = sum_p d(p)(d(p)-1) + 2U  (chi-identity), i.e. the ordered
   pair-circle incidence count equals the degree second moment minus 2U.
   For small boxes this is verified by *explicit* circle enumeration.
3. Odd N implies zero equilateral triangles: u.v = N/2 is not an integer.
   Verified by explicit vector-triple scan.
4. Shell complexity K (distinct squared radii from the box centre) and the
   ratio U / (K^(2/3) n^(4/3)) predicted by the sphere-shell incidence bound.
5. The conjecture-relevant normalisations
       R32 = U / n^(4/3),
       M53 = sum d^2 / (n^(5/3) (log log n)^2),
       S2  = sum d^2 / n^2      (classical 3/2 barrier constant shape).

Output: ../feed副本/degree_moment_evidence.json
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本", "degree_moment_evidence.json"))


def representations(N: int) -> list[tuple[int, int, int]]:
    """All integer vectors v with |v|^2 = N (signed, ordered)."""
    lim = math.isqrt(N)
    out: list[tuple[int, int, int]] = []
    for x in range(-lim, lim + 1):
        for y in range(-lim, lim + 1):
            z2 = N - x * x - y * y
            if z2 < 0:
                continue
            z = math.isqrt(z2)
            if z * z == z2:
                out.append((x, y, z))
                if z:
                    out.append((x, y, -z))
    return sorted(set(out))


def undirected(reps: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
    """One representative per pair {v,-v}, chosen lexicographically positive."""
    seen: set[tuple[int, int, int]] = set()
    out = []
    for v in reps:
        if v in seen:
            continue
        w = tuple(-c for c in v)
        seen.add(v)
        seen.add(w)
        out.append(v if v > w else w)
    return out


def box_data(B: int, N: int) -> dict:
    n = B ** 3
    reps = representations(N)
    dirs = undirected(reps)
    m = len(dirs)

    # closed form (L2) and direct degree sum
    u_closed = sum((B - abs(v[0])) * (B - abs(v[1])) * (B - abs(v[2])) for v in dirs)

    deg: Counter[tuple[int, int, int]] = Counter()
    for x in range(B):
        for y in range(B):
            for z in range(B):
                p = (x, y, z)
                for v in dirs:
                    q = (x + v[0], y + v[1], z + v[2])
                    if all(0 <= c < B for c in q):
                        deg[p] += 1
                    q = (x - v[0], y - v[1], z - v[2])
                    if all(0 <= c < B for c in q):
                        deg[p] += 1
    u_direct = sum(deg.values()) // 2
    d2 = sum(d * d for d in deg.values())

    # triangles through the box: u, w, u-w all of squared length N
    Nset = set(reps)
    tri_dirs = [(u, w) for u in dirs for w in dirs
                if u != w and (u[0] - w[0], u[1] - w[1], u[2] - w[2]) in Nset]
    triangles = 0
    for u, w in tri_dirs:
        for x in range(B):
            for y in range(B):
                for z in range(B):
                    q = (x + u[0], y + u[1], z + u[2])
                    r = (x + w[0], y + w[1], z + w[2])
                    if all(0 <= c < B for c in q) and all(0 <= c < B for c in r):
                        triangles += 1
    triangles //= 3

    # shell complexity about the box centre (use doubled coordinates, exact ints)
    c = B - 1
    radii = {(2 * x - c) ** 2 + (2 * y - c) ** 2 + (2 * z - c) ** 2
             for x in range(B) for y in range(B) for z in range(B)}
    K = len(radii)

    # explicit circle-incidence identity, only for small n (O(n^2 * d)).
    # Count, for each ordered pair (q,r), the points p with |p-q|^2=|p-r|^2=N.
    # This is an independent enumeration: p is found from q's neighbour list,
    # then verified by an explicit squared-distance test against r.
    circle_inc_explicit = None
    if n <= 800:
        pts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
        ptset = set(pts)
        neighbours: dict[tuple[int, int, int], list[tuple[int, int, int]]] = {}
        for q in pts:
            nbrs = []
            for v in reps:
                p = (q[0] + v[0], q[1] + v[1], q[2] + v[2])
                if p in ptset:
                    nbrs.append(p)
            neighbours[q] = nbrs
        total = 0
        for q in pts:
            for p in neighbours[q]:
                for r in pts:
                    if r == q:
                        continue
                    if sum((p[i] - r[i]) ** 2 for i in range(3)) == N:
                        total += 1
        circle_inc_explicit = total

    # local density at the unit-distance scale: max #points in a ball of
    # radius 2*sqrt(N) in lattice coordinates (= radius 2 after rescaling).
    # Exact, but only run for small cases (O(n * #vectors with |w|^2<=4N)).
    max_local_density = None
    if n <= 2000 and 4 * N <= 100:
        lim2 = math.isqrt(4 * N)
        wlist = [(a, b, c) for a in range(-lim2, lim2 + 1)
                 for b in range(-lim2, lim2 + 1)
                 for c in range(-lim2, lim2 + 1)
                 if a * a + b * b + c * c <= 4 * N]
        max_local_density = 0
        for x in range(B):
            for y in range(B):
                for z in range(B):
                    cnt = sum(1 for w in wlist
                              if 0 <= x + w[0] < B and 0 <= y + w[1] < B
                              and 0 <= z + w[2] < B)
                    if cnt > max_local_density:
                        max_local_density = cnt

    # multiplicity of the circle family: a nondegenerate circle of radius<1
    # lies on exactly two unit spheres, hence has at most one generating pair.
    circle_pair_multiple = None
    if n <= 800:
        seen_circles: dict[tuple, tuple[int, int, int, int, int, int]] = {}
        pts_small = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
        multiple = 0
        for i in range(len(pts_small)):
            for j in range(i + 1, len(pts_small)):
                q, r = pts_small[i], pts_small[j]
                dqr2 = sum((q[k] - r[k]) ** 2 for k in range(3))
                if dqr2 == 0 or dqr2 >= 4 * N:
                    continue
                # circle key: centre sum q+r (doubled centre) and unoriented
                # normal r-q. Equal centres + parallel normals force the
                # generating unordered pair to be the same.
                centre2 = tuple(q[k] + r[k] for k in range(3))
                normal = tuple(r[k] - q[k] for k in range(3))
                canon_dir = normal if normal > tuple(-c for c in normal) \
                            else tuple(-c for c in normal)
                key = (centre2, canon_dir, 4 * N - dqr2)
                pair = frozenset((q, r))
                if key in seen_circles and seen_circles[key] != pair:
                    multiple += 1
                seen_circles[key] = pair
        circle_pair_multiple = multiple

    ll = math.log(math.log(n)) if n > 16 else None
    return {
        "B": B,
        "N": N,
        "n": n,
        "r3": len(reps),
        "m": m,
        "U_closed_form": u_closed,
        "U_direct_degree": u_direct,
        "U_match": u_closed == u_direct,
        "degree_histogram": dict(sorted(Counter(deg.values()).items())),
        "sum_deg_squared": d2,
        "circle_identity_rhs": d2 - 2 * u_direct,
        "circle_incidence_explicit": circle_inc_explicit,
        "circle_identity_match": None if circle_inc_explicit is None
                                 else circle_inc_explicit == d2 - 2 * u_direct,
        "equilateral_dir_pairs": len(tri_dirs),
        "triangles": triangles,
        "odd_N": N % 2 == 1,
        "max_local_density_radius2sqrtN": max_local_density,
        "circle_pair_multiplicity_violations": circle_pair_multiple,
        "shell_K": K,
        "shell_bound_ratio": u_direct / (K ** (2.0 / 3.0) * n ** (4.0 / 3.0)),
        "R32": u_direct / n ** (4.0 / 3.0),
        "second_moment_over_n2": d2 / (n * n),
        "second_moment_over_target": None if ll is None
                                     else d2 / (n ** (5.0 / 3.0) * ll * ll),
        "loglog_n": ll,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true",
                    help="include the explicit O(n^2 m) circle-incidence check (B<=8)")
    args = ap.parse_args()
    cases = [
        # odd N: WP2/Chowla congruence class N = 3 mod 8, squarefree where noted
        (8, 3), (8, 11), (10, 11), (12, 11), (12, 19), (14, 19),
        (16, 43), (18, 43), (20, 67), (24, 67),
        # even N: equilateral triangles become possible
        (8, 2), (10, 6), (12, 6), (14, 14), (16, 14), (20, 22),
    ]
    if args.small:
        cases = [(B, N) for B, N in cases if B <= 8]
    results = [box_data(B, N) for B, N in cases]
    payload = {
        "tool": "degree_moment_probe.py",
        "scope": "L1/L2, exact integer counting; floats only for reported ratios",
        "purpose": "second-moment reformulation and circle-incidence identity",
        "cases": results,
        "all_u_match": all(r["U_match"] for r in results),
        "all_circle_identity_match": all(
            r["circle_identity_match"] for r in results
            if r["circle_identity_match"] is not None),
        "odd_cases_triangle_free": all(
            r["triangles"] == 0 for r in results if r["odd_N"]),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2)
    print(json.dumps({k: v for k, v in payload.items() if k != "cases"}, indent=2))
    for r in results:
        print(f"B={r['B']:>3} N={r['N']:>3} n={r['n']:>7} m={r['m']:>4} "
              f"U={r['U_direct_degree']:>9} d2/n^2={r['second_moment_over_n2']:.4f} "
              f"d2/target={r['second_moment_over_target']} "
              f"tri={r['triangles']} K={r['shell_K']} shell={r['shell_bound_ratio']:.3f}")


if __name__ == "__main__":
    main()
