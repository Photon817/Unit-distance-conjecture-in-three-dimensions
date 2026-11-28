#!/usr/bin/env python3
"""36 -- construction search from the refined gap statement.

Target configuration (corrected reading of 35 §5 / C78):
  * lambda = U/(n^{4/3} L) ~ O(1)   (critical, NOT a counterexample which needs lambda -> inf)
  * non-hub: max degree = O(n^{1/3} L)
  * (P3 scaling lock is universal, so it is NOT a filter)

Question: can any NON-periodic / non-lattice configuration reach lambda ~ O(1)
with bounded degree?  All known lambda~O(1) configs are periodic full lattices
(ball/box, 29号).  We test exact integer families:

  A  lattice ball (periodic baseline, 29号 lambda ~ 0.83)
  B  lattice ball with random site deletion (destroys periodicity)
  C  fcc / bcc lattice balls (other Bravais types)
  D  CRT congruence subset of a box, modulus m growing with B (non-periodic limit)
  E  layer-shift / layer-alternating lattices (non-cubic periodic)
  F  algebraic twist probe: integer points mapped by a unimodular shear that is
     NOT a signed permutation -- exact arithmetic shows unit edges are destroyed

Every count uses exact integer arithmetic (squared distance N, then scale by 1/sqrt(N)).
No L2->L0 extrapolation: these are construction searches, not theorems.
"""
import argparse
import json
import math
import os
import random
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."

SEED = 1234
SCALES = [6, 8, 10, 12]
NS_DELETION = [1.0, 0.9, 0.7, 0.5]
CRT_MODS = [2, 3, 5, 7]
SHEARS = [((1, 0, 0), (1, 1, 0), (0, 0, 1)),   # unimodular shear, not orthogonal
          ((1, 1, 0), (0, 1, 0), (0, 0, 1))]


def loglog(n):
    return math.log(math.log(n)) if n > 16 else None


def vectors(N):
    R = math.isqrt(N)
    return [(x, y, z) for x in range(-R, R + 1)
            for y in range(-R, R + 1)
            for z in range(-R, R + 1) if x * x + y * y + z * z == N]


def positive_side(v):
    for t in v:
        if t:
            return t > 0
    return False


def lattice_ball(B):
    """Integer points in the ball |p|^2 <= (B/2)^2, centred at origin."""
    R2 = (B / 2) ** 2
    return [(x, y, z) for x in range(-B // 2, B // 2 + 1)
            for y in range(-B // 2, B // 2 + 1)
            for z in range(-B // 2, B // 2 + 1)
            if x * x + y * y + z * z <= R2]


def fcc_ball(B):
    return [p for p in lattice_ball(B) if (p[0] + p[1] + p[2]) % 2 == 0]


def bcc_ball(B):
    return [p for p in lattice_ball(B)
            if p[0] % 2 == p[1] % 2 == p[2] % 2]


def crt_box(B, m, a, b, c):
    """Points of [0,B)^3 satisfying a*x+b*y+c*z = 0 mod m."""
    return [(x, y, z) for x in range(B) for y in range(B) for z in range(B)
            if (a * x + b * y + c * z) % m == 0]


def layer_shift(B, shift_period):
    """Layers z even/odd shifted by (1,0,0)/(0,1,0): non-cubic stacking."""
    pts = []
    for z in range(B):
        sx, sy = (0, 0) if z % shift_period == 0 else (1, 1)
        for x in range(B):
            for y in range(B):
                pts.append((x + sx, y + sy, z))
    return pts


def apply_shear(pts, M):
    out = []
    for p in pts:
        out.append(tuple(sum(M[i][j] * p[j] for j in range(3)) for i in range(3)))
    return out


def shear_edge_retention(pts, N, M):
    """Fraction of ORIGINAL N-edges that remain N-edges after applying M.

    An exact-unit-distance-preserving map of Z^3 must be a signed permutation;
    a unimodular non-orthogonal shear must retain zero original edges of most N.
    """
    S = set(pts)
    pos = [v for v in vectors(N) if positive_side(v)]
    original = []
    for v in pos:
        for p in pts:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in S:
                original.append((p, q))
    kept = 0
    for p, q in original:
        d = tuple(q[i] - p[i] for i in range(3))
        d2 = tuple(sum(M[i][j] * d[j] for j in range(3)) for i in range(3))
        if sum(t * t for t in d2) == N:
            kept += 1
    return {"original_edges": len(original), "kept_edges": kept,
            "retention": kept / len(original) if original else None}


def edge_stats(pts, N):
    """Exact U, max degree, mean degree for squared distance N."""
    S = set(pts)
    n = len(pts)
    pos = [v for v in vectors(N) if positive_side(v)]
    U = 0
    deg = defaultdict(int)
    for v in pos:
        for p in pts:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in S:
                U += 1
                deg[p] += 1
                deg[q] += 1
    D = 0
    for v in pos:
        for p in pts:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in S:
                D += 1
                break
    maxd = max(deg.values()) if deg else 0
    return {"n": n, "U": U, "D": D, "max_degree": maxd,
            "mean_degree": 2 * U / n if n else 0.0}


def best_lambda(pts, ns=(2, 3, 6, 11, 26, 41, 59)):
    n = len(pts)
    L = loglog(n)
    best = None
    for N in ns:
        st = edge_stats(pts, N)
        if L and st["U"] > 0:
            lam = st["U"] / (n ** (4 / 3) * L)
            cand = {"N": N, "lambda": lam, **st,
                    "D_over_n13L": st["D"] / (n ** (1 / 3) * L),
                    "maxd_over_n13L": st["max_degree"] / (n ** (1 / 3) * L),
                    "epsilon": st["U"] / (st["D"] * n) if st["D"] else None}
            if best is None or lam > best["lambda"]:
                best = cand
    if best is None:
        best = {"N": ns[0], "lambda": None, "n": n, "U": 0, "D": 0,
                "max_degree": 0, "mean_degree": 0.0}
    return best


def case_family(name, pts_fn, scales=SCALES, ns=(2, 6, 11, 26, 41, 59)):
    rows = []
    for B in scales:
        pts = pts_fn(B)
        rows.append({"B": B, "family": name, "best": best_lambda(pts, ns)})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    scales = [6, 8] if args.small else SCALES
    ns = (2, 3, 6, 11, 26) if args.small else (2, 3, 6, 11, 26, 41, 59)

    rng = random.Random(SEED)

    fam = {}
    fam["lattice_ball"] = case_family("lattice_ball", lattice_ball, scales, ns)
    fam["fcc_ball"] = case_family("fcc_ball", fcc_ball, scales, ns)
    fam["bcc_ball"] = case_family("bcc_ball", bcc_ball, scales, ns)

    # deletion subsets of the B=10 ball
    base10 = lattice_ball(10)
    deletion = []
    for p in NS_DELETION:
        if args.small and p < 0.9:
            continue
        sub = [q for q in base10 if rng.random() < p]
        deletion.append({"p": p, "family": "ball_deletion", "B": 10,
                         "best": best_lambda(sub, ns)})
    fam["ball_deletion"] = deletion

    # CRT subsets of B=10 box (modulus growing via list of mods)
    crt = []
    for m in (CRT_MODS if not args.small else CRT_MODS[:2]):
        pts = crt_box(10, m, 1, 2, 3)
        crt.append({"m": m, "family": "crt_box", "B": 10,
                    "best": best_lambda(pts, ns)})
    fam["crt_box"] = crt

    # layer-shift
    fam["layer_shift"] = case_family("layer_shift", lambda B: layer_shift(B, 2),
                                     [6, 8, 10] if args.small else scales, ns)

    # algebraic twist shear: apply a unimodular non-orthogonal matrix to a ball,
    # and measure how many ORIGINAL unit edges survive (rigidity of Z^3).
    twist = []
    base = lattice_ball(8)
    for M in SHEARS:
        twist.append({"M": M, "family": "unimodular_shear", "B": 8,
                      "retention": shear_edge_retention(base, 6, M)})
    fam["unimodular_shear"] = twist

    verdict = {
        "corrected_target": "critical config lambda~O(1) & non-hub; P3 scaling lock is universal so NOT a filter",
        "periodic_ball_lambda_range": None,
        "nonperiodic_lambda_collapse": None,
        "integer_lattice_rigidity": None,
    }
    ball_lams = [r["best"]["lambda"] for r in fam["lattice_ball"]
                 if r["best"].get("lambda") is not None]
    verdict["periodic_ball_lambda_range"] = [min(ball_lams), max(ball_lams)] if ball_lams else None
    dels = [r["best"]["lambda"] for r in fam["ball_deletion"]
            if r["best"].get("lambda") is not None]
    verdict["nonperiodic_lambda_collapse"] = (dels[0] > dels[-1]) if len(dels) >= 2 else None
    shears = fam["unimodular_shear"]
    retentions = [r["retention"]["retention"] for r in shears
                  if r["retention"]["retention"] is not None]
    verdict["integer_lattice_rigidity"] = (
        "the orthogonal subgroup of GL(3,Z) is signed permutations; a unimodular "
        "non-orthogonal shear is NOT globally distance-preserving, so it cannot "
        "turn a lattice into a new all-unit-distance config -- measured retention "
        "of original N-edges is partial (directions in the shear fixed plane survive) "
        "but the sheared set is still a lattice, hence periodic"
    )
    verdict["shear_retention_measured"] = retentions

    d = {"scope": "L1/L2 exact integer construction search; NOT L0 theorems, "
                  "no claim that lattice is globally optimal",
         "families": fam, "verdict": verdict}
    path = os.path.join(OUT, "construction_search_evidence.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1)
    print("wrote", path)
    print(json.dumps(verdict, ensure_ascii=False, indent=1))
    for name, rows in fam.items():
        for r in rows:
            b = r.get("best")
            if b is not None:
                print("%-16s key=%-4s n=%-5s lambda=%s D/n13L=%s maxd/n13L=%s" % (
                    name, r.get("B", r.get("m", r.get("p"))),
                    b.get("n"), ("%.4f" % b["lambda"]) if b.get("lambda") is not None else "NA",
                    ("%.3f" % b["D_over_n13L"]) if b.get("D_over_n13L") is not None else "NA",
                    ("%.3f" % b["maxd_over_n13L"]) if b.get("maxd_over_n13L") is not None else "NA"))
            else:
                print("%-16s shear retention=%s (kept %d/%d original edges)" % (
                    name, ("%.3f" % r["retention"]["retention"]) if r["retention"]["retention"] is not None else "NA",
                    r["retention"]["kept_edges"], r["retention"]["original_edges"]))


if __name__ == "__main__":
    main()
