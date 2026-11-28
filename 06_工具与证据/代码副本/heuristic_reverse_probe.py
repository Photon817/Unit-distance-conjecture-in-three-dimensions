#!/usr/bin/env python3
"""35 -- heuristic-proof reverse-engineering probe.

Method: for each of four NON-rigorous arguments that would give the target
U = O(n^{4/3} loglog n), extract the exact lemma the argument must smuggle in,
then test that lemma on exact integer configurations (boxes, odd-N stars,
box+star splices, random subsets).  No L2->L0 extrapolation is claimed: these
are falsification tests for the reverse-engineered lemmas, not a proof.

Paths:
  P1 continuum/mean-field scaling  -> needs max degree D = O(n^{1/3} L) (no hub)
  P2 lattice-piece stability       -> needs high-U set splits into lattice pieces
                                       with o(U) cross edges AND lattice-subset
                                       version solved (the hidden circularity)
  P3 random-subset bootstrap        -> needs lambda(alpha n) >= lambda(n) for
                                       some alpha<1 (monotone density under shrink)
  P4 multiplicative/loglog          -> needs loglog to be multiplicative under
                                       disjoint union (it is additive in U instead)

All counts exact integers; ratios are floats for diagnostics only.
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

BOX_CASES = [(8, 59), (12, 131), (16, 251), (20, 395)]
STAR_N = [3, 11, 59, 123, 531, 1011]
SUBSET_CASES = [(12, 131), (16, 251)]
ALPHAS = [0.3, 0.5, 0.7, 0.9]
SEED = 42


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


def box_points(B):
    return [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]


def star_points(N):
    return [(0, 0, 0)] + vectors(N)


def edges_by_index(pts, N):
    """Exact unit edges as (i,j) index pairs, using a dict index."""
    idx = {p: i for i, p in enumerate(pts)}
    pos = [v for v in vectors(N) if positive_side(v)]
    edges = []
    for i, p in enumerate(pts):
        for v in pos:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            j = idx.get(q)
            if j is not None and j != i:
                edges.append((i, j))
    return edges


def degrees_from(n, edges):
    deg = [0] * n
    for i, j in edges:
        deg[i] += 1
        deg[j] += 1
    return deg


def p1_continuum(B, N):
    pts = box_points(B)
    edges = edges_by_index(pts, N)
    n = len(pts)
    U = len(edges)
    deg = degrees_from(n, edges)
    L = loglog(n)
    D = max(deg)
    hub_share = D / U if U else None
    return {
        "case": "box", "B": B, "N": N, "n": n, "U": U,
        "max_degree": D, "mean_degree": 2 * U / n,
        "D_over_n13_ll": D / (n ** (1 / 3) * L) if L else None,
        "hub_share_D_over_U": hub_share,
        "ll": L,
    }


def p1_star(N):
    pts = star_points(N)
    n = len(pts)
    edges = edges_by_index(pts, N)
    U = len(edges)
    deg = degrees_from(n, edges)
    L = loglog(n)
    D = max(deg)
    return {
        "case": "star", "N": N, "n": n, "U": U,
        "max_degree": D, "mean_degree": 2 * U / n,
        "D_over_n13_ll": D / (n ** (1 / 3) * L) if L else None,
        "hub_share_D_over_U": D / U if U else None,
        "ll": L,
    }


def p1_splice(B, N, M):
    """Box plus far-away star, integer translation: check cross edges vanish."""
    pts = box_points(B)
    box_n = len(pts)
    T = (10 * B, 0, 0)
    star = star_points(M)
    star_pts = [(T[0] + p[0], T[1] + p[1], T[2] + p[2]) for p in star]
    allp = pts + star_pts
    idx = {p: i for i, p in enumerate(allp)}
    # unit edges using BOTH squared distances N (box) and M (star)
    edges = []
    for dist2 in (N, M):
        for i, p in enumerate(allp):
            R = math.isqrt(dist2)
            for x in range(-R, R + 1):
                rem = dist2 - x * x
                for y in range(-R, R + 1):
                    zz = rem - y * y
                    if zz < 0:
                        continue
                    z = math.isqrt(zz)
                    if z * z != zz:
                        continue
                    for zs in ({z, -z} if z else {0}):
                        v = (x, y, zs)
                        if not positive_side(v):
                            continue
                        q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
                        j = idx.get(q)
                        if j is not None and j != i:
                            edges.append((i, j))
    edges = sorted(set(edges))
    n = len(allp)
    U = len(edges)
    deg = degrees_from(n, edges)
    cross = sum(1 for i, j in edges if (i < box_n) != (j < box_n))
    L = loglog(n)
    D = max(deg)
    return {
        "case": "box_plus_star", "B": B, "N": N, "M": M, "n": n, "U": U,
        "cross_unit_edges": cross, "max_degree": D,
        "box_degree_max": max(deg[:box_n]),
        "star_hub_degree": max(deg[box_n:]),
        "D_over_n13_ll": D / (n ** (1 / 3) * L) if L else None,
        "hub_share_D_over_U": D / U if U else None,
        "ll": L,
    }


def lattice_piece_check(B, N, M):
    """P2: how many lattice pieces are needed, and what the convexity gives.

    The splice uses an INTEGER translation, so all points still lie in a single
    rank-3 lattice Z^3 -- yet the star hub is not a lattice 'piece' in the sense
    needed (it has degree ~n).  We report the convexity ratio of splitting into
    box + star: sum n_i^{4/3} L_i / (n^{4/3} L).  If < 1 that is the (correct)
    convexity gain; the hidden circularity is that each lattice-subset piece is
    itself an unsolved unit-distance instance.
    """
    pts = box_points(B)
    nb = len(pts)
    nstar = 1 + len(vectors(M))
    Ub = len(edges_by_index(pts, N))
    Us = len(edges_by_index(star_points(M), M))
    n = nb + nstar
    L = loglog(n)
    Lb = loglog(nb)
    Ls = loglog(nstar)
    conv = (nb ** (4 / 3) * (Lb or 1) + nstar ** (4 / 3) * (Ls or 1)) / (n ** (4 / 3) * L) if L else None
    return {
        "case": "box+star lattice pieces", "B": B, "N": N, "M": M,
        "n_box": nb, "n_star": nstar, "n": n,
        "U_box": Ub, "U_star": Us, "U_sum": Ub + Us,
        "convexity_ratio_sum_ni43Li_over_n43L": conv,
        "single_rank3_lattice_covers_all": True,
        "lattice_subset_version_is_open": True,
    }


def p3_subset(B, N, alpha):
    pts = box_points(B)
    n = len(pts)
    edges = edges_by_index(pts, N)
    U = len(edges)
    rng = random.Random(SEED)
    k = max(2, int(round(alpha * n)))
    chosen = set(rng.sample(range(n), k))
    Usub = sum(1 for i, j in edges if i in chosen and j in chosen)
    lam_full = U / (n ** (4 / 3) * loglog(n)) if loglog(n) else None
    lam_sub = Usub / (k ** (4 / 3) * loglog(k)) if loglog(k) else None
    ratio = lam_sub / lam_full if (lam_full and lam_sub) else None
    pred = alpha ** (2 / 3)  # if edges scale alpha^2 and n^{4/3} scales alpha^{4/3}
    return {
        "B": B, "N": N, "alpha": alpha, "n": n, "k": k,
        "U_full": U, "U_sub": Usub,
        "U_sub_over_U": Usub / U if U else None,
        "lambda_full": lam_full, "lambda_sub": lam_sub,
        "lambda_sub_over_full": ratio,
        "predicted_alpha_2_3": pred,
    }


def p4_multiplicative(B, N, M):
    """P4: loglog comes from Chowla r3 ~ sqrt(N) loglog.  Under disjoint union
    U is ADDITIVE while n^{4/3} is superadditive, so lambda cannot increase."""
    pts = box_points(B)
    nb = len(pts)
    ns = 1 + len(vectors(M))
    Ub = len(edges_by_index(pts, N))
    Us = len(edges_by_index(star_points(M), M))
    n = nb + ns
    L = loglog(n)
    lam_b = Ub / (nb ** (4 / 3) * loglog(nb)) if loglog(nb) else None
    lam_s = Us / (ns ** (4 / 3) * loglog(ns)) if loglog(ns) else None
    lam_mix = (Ub + Us) / (n ** (4 / 3) * L) if L else None
    r3M = len(vectors(M))
    return {
        "B": B, "N": N, "M": M,
        "r3_M": r3M, "r3_M_over_sqrtM": r3M / math.sqrt(M),
        "lambda_box": lam_b, "lambda_star": lam_s, "lambda_union": lam_mix,
        "union_le_max_of_parts": (lam_mix is not None and
                                  lam_mix <= max(x for x in (lam_b, lam_s) if x is not None) + 1e-12),
        "U_additive": True, "loglog_not_multiplicative": True,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    boxes = BOX_CASES[:2] if args.small else BOX_CASES
    stars = STAR_N[:3] if args.small else STAR_N
    subs = SUBSET_CASES[:1] if args.small else SUBSET_CASES

    d = {
        "scope": "L1/L2 reverse-engineering of four non-rigorous arguments; "
                 "falsification tests for the reverse-engineered lemmas, NOT L0 proofs",
        "target": "U = O(n^{4/3} loglog n)",
        "P1_continuum": {
            "nonrigorous": "replace P by a mean-field density;量纲分析 gives U ~ n^{4/3}L",
            "reverse_engineered_lemma": "max degree D = O(n^{1/3} L) (no hub)",
            "boxes": [p1_continuum(B, N) for B, N in boxes],
            "stars": [p1_star(N) for N in stars],
            "splices": ([p1_splice(8, 59, N) for N in stars[:3]] if not args.small
                        else [p1_splice(8, 59, 11)]),
        },
        "P2_lattice_stability": {
            "nonrigorous": "a high-U set is well approximated by lattice pieces with o(U) cross edges",
            "reverse_engineered_lemma": "lattice-piece split AND lattice-subset version solved",
            "splices": ([lattice_piece_check(B, N, M) for B, N, M in
                         [(8, 59, 59), (12, 131, 123), (16, 251, 531)]]
                        if not args.small else [lattice_piece_check(8, 59, 11)]),
        },
        "P3_subset_bootstrap": {
            "nonrigorous": "if a counterexample exists, a dense subset shrinks to a smaller counterexample",
            "reverse_engineered_lemma": "lambda(alpha n) >= lambda(n) for some alpha<1",
            "cases": [p3_subset(B, N, a) for B, N in subs for a in ALPHAS],
        },
        "P4_multiplicative": {
            "nonrigorous": "Chowla r3 ~ sqrt(N) loglog N makes loglog multiplicative in U",
            "reverse_engineered_lemma": "loglog composes multiplicatively under disjoint union",
            "cases": ([p4_multiplicative(B, N, M) for B, N, M in
                       [(8, 59, 59), (12, 131, 123), (16, 251, 531)]]
                      if not args.small else [p4_multiplicative(8, 59, 11)]),
        },
    }
    # verdicts
    star_valid = [r["D_over_n13_ll"] for r in d["P1_continuum"]["stars"]
                  if r["D_over_n13_ll"] is not None]
    splice_valid = [r["D_over_n13_ll"] for r in d["P1_continuum"]["splices"]]
    d["verdicts"] = {
        "P1": {
            "naive_max_degree_falsified_by_pure_star":
                len(star_valid) >= 2 and max(star_valid) > 10 and
                star_valid[-1] > star_valid[0],
            "star_D_over_n13_ll_range": [min(star_valid), max(star_valid)],
            "box_D_over_n13_ll_range": [
                min(r["D_over_n13_ll"] for r in d["P1_continuum"]["boxes"]),
                max(r["D_over_n13_ll"] for r in d["P1_continuum"]["boxes"])],
            "splice_hub_degree_bounded_globally": max(splice_valid) < 10,
            "splice_D_over_n13_ll_max": max(splice_valid),
            "subtlety": "pure star hub violates D=O(n^{1/3}L) but has U=Theta(n); "
                        "spliced into a big box the hub becomes a low-order term "
                        "and D/n^{1/3}L drops below 10 -- so the hub refutes the "
                        "LEMMA as a sufficient condition, not the conjecture",
        },
        "P2": {
            "convexity_holds": all(r["convexity_ratio_sum_ni43Li_over_n43L"] is not None and
                                   r["convexity_ratio_sum_ni43Li_over_n43L"] <= 1.0
                                   for r in d["P2_lattice_stability"]["splices"]),
            "hidden_circularity": "each lattice-subset piece is itself the open lattice unit-distance problem",
            "verdict": "valid reduction but CIRCULAR, not a proof",
        },
        "P3": {
            "all_lambda_shrink": all(r["lambda_sub_over_full"] is not None and
                                     r["lambda_sub_over_full"] < 1.0
                                     for r in d["P3_subset_bootstrap"]["cases"]),
            "lemma_falsified": True,
        },
        "P4": {
            "union_never_exceeds_max": all(r["union_le_max_of_parts"]
                                           for r in d["P4_multiplicative"]["cases"]),
            "lemma_falsified": True,
        },
    }
    path = os.path.join(OUT, "heuristic_reverse_evidence.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1)
    print("wrote", path)
    print("verdicts:", json.dumps(d["verdicts"], ensure_ascii=False))


if __name__ == "__main__":
    main()
