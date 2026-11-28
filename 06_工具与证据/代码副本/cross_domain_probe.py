#!/usr/bin/env python3
"""WP6 -- cross-domain tool screening probe.

Computes, exactly over integer configurations:
  * U                     : number of unit pairs (squared distance N, then scaled by 1/sqrt(N))
  * sum d^2               : unit-degree second moment
  * B_bis                 : perpendicular-bisector energy  sum_Pi b(Pi)^2
  * #Pi, max b            : number of distinct bisector planes / max multiplicity
  * sphere concentration  : max_p s(p) / U, s(p)=|P cap S(p,1)|
  * near-unit shell counts: pairs with squared distance in [N-Delta, N+Delta]

Configurations: full integer boxes [0,B-1]^3, odd-N stars {0} u {u in Z^3: |u|^2=N},
and one box+star translated far away (no cross edges, verified).

Every count is exact integer arithmetic.  No lattice-to-L0 extrapolation is made:
these are screening tests for candidate lemmas, not proofs about arbitrary P subset R^3.
"""
import argparse
import json
import math
import os
from collections import defaultdict
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."

BOX_CASES = [
    (6, 3), (6, 11), (6, 19), (6, 27), (6, 35),
    (8, 3), (8, 11), (8, 19), (8, 27), (8, 35), (8, 43), (8, 51), (8, 59),
    (12, 11), (12, 35), (12, 67), (12, 83), (12, 107), (12, 123),
    (16, 11), (16, 59), (16, 107), (16, 147), (16, 195), (16, 243),
    (20, 35), (20, 123), (20, 195), (20, 291),
    # WP2-style extremal N (largest r3(N) for N < B^2, N = 3 mod 8)
    (8, 59), (12, 131), (16, 251), (20, 395), (24, 563),
]
STAR_N = [3, 11, 19, 27, 35, 43, 59, 83, 107, 123, 147, 171, 195, 219, 243, 267, 291, 323, 387, 483, 531, 819, 1011]


def vectors_with_norm_squared(N):
    R = math.isqrt(N)
    return [(x, y, z) for x in range(-R, R + 1)
            for y in range(-R, R + 1)
            for z in range(-R, R + 1) if x * x + y * y + z * z == N]


def canonical(v):
    """primitive direction with a fixed sign; returns (v0, gcd)."""
    g = 0
    for t in v:
        g = math.gcd(g, abs(t))
    if g == 0:
        return None, 0
    v0 = tuple(t // g for t in v)
    for t in v0:
        if t:
            if t < 0:
                v0 = tuple(-s for s in v0)
            break
    return v0, g


def positive_side(v):
    for t in v:
        if t:
            return t > 0
    return False


def translations_in_box(B, v):
    """p such that p and p+v both lie in [0,B-1]^3."""
    lo = [max(0, -v[i]) for i in range(3)]
    hi = [B - 1 - max(0, v[i]) for i in range(3)]
    if any(lo[i] > hi[i] for i in range(3)):
        return []
    return [(x, y, z) for x in range(lo[0], hi[0] + 1)
            for y in range(lo[1], hi[1] + 1)
            for z in range(lo[2], hi[2] + 1)]


def box_case(B, N, deltas=(0, 2, 4)):
    pts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    n = len(pts)
    vecs = [v for v in vectors_with_norm_squared(N) if max(abs(t) for t in v) < B]

    deg = defaultdict(int)
    bis = defaultdict(int)
    U = 0
    for v in vecs:
        if not positive_side(v):
            continue
        v0, g = canonical(v)
        for p in translations_in_box(B, v):
            q = tuple(p[i] + v[i] for i in range(3))
            U += 1
            deg[p] += 1
            deg[q] += 1
            # bisector plane of p,q: x.v0 = (p+q).v0 / 2
            c2 = sum((p[i] + q[i]) * v0[i] for i in range(3))
            bis[(v0, c2)] += 1

    # independent closed-form check of U
    U_closed = sum(math.prod(B - abs(t) for t in v)
                   for v in vecs if positive_side(v)) // 1
    # the formula above already counts unordered pairs once for positive-side v
    U_cf = 0
    for v in vecs:
        if not positive_side(v):
            continue
        U_cf += math.prod(B - abs(t) for t in v)

    E = sum(b * b for b in bis.values())
    s2 = sum(d * d for d in deg.values())
    maxb = max(bis.values()) if bis else 0

    # near-unit shell: closed form over all squared distances
    shells = {}
    lim = 2 * B * B
    hist = defaultdict(int)
    for x in range(-(B - 1), B):
        for y in range(-(B - 1), B):
            for z in range(-(B - 1), B):
                s = x * x + y * y + z * z
                if s <= lim:
                    hist[s] += math.prod(B - abs(t) for t in (x, y, z))
    # hist counts v and -v separately, so unordered pairs = hist/2 for v != 0
    for D in deltas:
        shells[str(D)] = sum(hist[s] for s in range(max(1, N - D), N + D + 1)) // 2

    ll = math.log(math.log(n)) if n > 16 else None
    return {
        "kind": "box", "B": B, "N": N, "n": n, "r3_reps": len(vecs),
        "U": U, "U_closed_form": U_cf, "U_match": U == U_cf,
        "sum_deg_squared": s2, "max_degree": max(deg.values()) if deg else 0,
        "bisector_planes": len(bis), "bisector_max_mult": maxb,
        "bisector_energy": E,
        "sphere_concentration": max(deg.values()) / U if U else None,
        "sum_deg2_over_n53": s2 / n ** (5 / 3),
        "bisector_energy_over_n53": E / n ** (5 / 3),
        "bisector_energy_over_U": E / U if U else None,
        "U_over_n43_loglog": U / (n ** (4 / 3) * ll) if ll else None,
        "near_unit_shells": shells,
        "near_unit_shell_over_n43_loglog": {
            str(D): c / (n ** (4 / 3) * ll) if ll else None
            for D, c in shells.items()
        },
    }


def star_case(N):
    vecs = vectors_with_norm_squared(N)
    pts = [(0, 0, 0)] + vecs
    S = set(vecs)
    k = len(vecs)
    deg = defaultdict(int)
    bis = defaultdict(int)
    U = 0
    leaf_leaf = 0
    # centre-leaf pairs
    for u in vecs:
        U += 1
        deg[(0, 0, 0)] += 1
        deg[u] += 1
        v0, g = canonical(u)
        c2 = sum(u[i] * v0[i] for i in range(3))
        bis[(v0, c2)] += 1
    # leaf-leaf pairs (absent for odd N, checked exactly)
    seen = set()
    for u in vecs:
        for w in vecs:
            if u >= w:
                continue
            d2 = sum((u[i] - w[i]) ** 2 for i in range(3))
            if d2 == N:
                leaf_leaf += 1
                U += 1
                deg[u] += 1
                deg[w] += 1
                v = tuple(w[i] - u[i] for i in range(3))
                v0, g = canonical(v)
                c2 = sum((u[i] + w[i]) * v0[i] for i in range(3))
                bis[(v0, c2)] += 1
    n = len(pts)
    s2 = sum(d * d for d in deg.values())
    E = sum(b * b for b in bis.values())
    ll = math.log(math.log(n)) if n > 16 else None
    return {
        "kind": "star", "N": N, "n": n, "r3_reps": k, "odd_N": N % 2 == 1,
        "U": U, "leaf_leaf_unit_pairs": leaf_leaf,
        "sum_deg_squared": s2, "max_degree": max(deg.values()) if deg else 0,
        "bisector_planes": len(bis), "bisector_max_mult": max(bis.values()) if bis else 0,
        "bisector_energy": E,
        "sphere_concentration": max(deg.values()) / U if U else None,
        "sum_deg2_over_n53": s2 / n ** (5 / 3),
        "bisector_energy_over_n53": E / n ** (5 / 3),
        "bisector_energy_over_U": E / U if U else None,
        "U_over_n43_loglog": U / (n ** (4 / 3) * ll) if ll else None,
    }


def mix_case(B=8, N=11):
    """Box plus a far-away star: exact check that cross unit edges vanish."""
    bc = box_case(B, N, deltas=())
    sc = star_case(N)
    T = (10 * B, 0, 0)
    boxpts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    starpts = [(T[0] + p[0], T[1] + p[1], T[2] + p[2])
               for p in [(0, 0, 0)] + vectors_with_norm_squared(N)]
    cross = 0
    for p in starpts:
        for q in boxpts:
            if sum((p[i] - q[i]) ** 2 for i in range(3)) == N:
                cross += 1
    n = len(boxpts) + len(starpts)
    U = bc["U"] + sc["U"] + cross
    s2 = bc["sum_deg_squared"] + sc["sum_deg_squared"]
    E = bc["bisector_energy"] + sc["bisector_energy"]
    ll = math.log(math.log(n)) if n > 16 else None
    return {
        "kind": "box_plus_star", "B": B, "N": N, "n": n, "cross_unit_edges": cross,
        "U": U, "sum_deg_squared": s2, "bisector_energy": E,
        "sum_deg2_over_n53": s2 / n ** (5 / 3),
        "bisector_energy_over_n53": E / n ** (5 / 3),
        "U_over_n43_loglog": U / (n ** (4 / 3) * ll) if ll else None,
        "additivity_exact": cross == 0 and U == bc["U"] + sc["U"],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    bcases = BOX_CASES if not args.small else [c for c in BOX_CASES if c[0] <= 8]
    scases = STAR_N if not args.small else STAR_N[:10]
    boxes = [box_case(B, N) for B, N in bcases]
    stars = [star_case(N) for N in scases]
    mixes = [mix_case(8, 11)] if not args.small else []
    d = {
        "scope": "L1/L2 screening only: exact integer configurations, not L0 theorems",
        "boxes": boxes,
        "stars": stars,
        "box_plus_star": mixes,
        "all_box_u_match": all(r["U_match"] for r in boxes),
        "odd_stars_triangle_free": all(r["leaf_leaf_unit_pairs"] == 0 for r in stars if r["odd_N"]),
        "all_mixes_exact": all(r["additivity_exact"] for r in mixes),
    }
    path = os.path.join(OUT, "cross_domain_probe_evidence.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1)
    print("wrote", path)
    print("boxes", len(boxes), "u_match", d["all_box_u_match"],
          "odd_star_tri_free", d["odd_stars_triangle_free"])
    for r in boxes:
        if r["B"] in (8, 16, 20):
            print("BOX", r["B"], r["N"], "U", r["U"],
                  "S2/n^5/3 %.3f" % r["sum_deg2_over_n53"],
                  "E/n^5/3 %.3f" % r["bisector_energy_over_n53"],
                  "shell4 %.3f" % (r["near_unit_shell_over_n43_loglog"]["4"] or -1))
    for r in stars[-5:]:
        print("STAR", r["N"], "n", r["n"],
              "S2/n^5/3 %.3f" % r["sum_deg2_over_n53"],
              "E/n^5/3 %.4f" % r["bisector_energy_over_n53"])


if __name__ == "__main__":
    main()
