#!/usr/bin/env python3
"""WP5n -- what is the B of Zahl's Corollary 3.2, and how big is it?

Corollary 3.2 (verbatim): "Let C be a set of n circles in R^3.  Suppose that at most
B circles can lie in a common algebraic variety of degree <= 400.  Then the circles
in C can be cut into O(n^{4/3+e} + n B^{1/2+e}) pseudo-segments."
Remark 3.1: only planes and spheres matter.

For the circle family Gamma = { C_pq } the circle C_pq lies in a plane H iff p-q is
parallel to the normal of H and the midpoint (p+q)/2 lies in H.  Hence

    B_plane(n) = max over translations c of  #{ p : p and p+n in P, (2p+n).n/2 = c }

i.e. the maximal number of *parallel* unit edges whose midpoints share one plane.
This is NOT the direction multiplicity r_n; it is r_n divided by the number of
distinct planes.  We compute it exactly for the complete box at the Psi-optimal N.
"""
import json, math, os
import numpy as np
import direction_norm_probe as m

OUT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."


def orbit_alpha(x, y, z):
    mlt = 6 if x == y == z else (2 if (x == y or y == z or x == z) else 1)
    nz = (x > 0) + (y > 0) + (z > 0)
    return (6 // mlt) * (2 ** nz) // 2


def measure(B):
    n = B ** 3
    L = m.ll(n)
    _, _, _, D, U, Q, MIN, S1 = m.sweep(B)
    Nst = max(U, key=lambda k: (D[k] * U[k] ** 2) ** (1.0 / 3.0))
    s = math.sqrt(Nst)
    R = int(s) + 1
    best_plane = 0
    best_dir = None
    nplanes_of_best = 0
    tot = 0
    for x in range(R + 1):
        for y in range(x, R + 1):
            for z in range(y, R + 1):
                if x * x + y * y + z * z != Nst:
                    continue
                a = orbit_alpha(x, y, z)
                Ls = (B - x, B - y, B - z)
                if min(Ls) <= 0:
                    continue
                g = np.arange(Ls[0])[:, None, None] * x + \
                    np.arange(Ls[1])[None, :, None] * y + \
                    np.arange(Ls[2])[None, None, :] * z
                vals, cnt = np.unique(g, return_counts=True)
                mx, npl = int(cnt.max()), len(vals)
                tot += a * Ls[0] * Ls[1] * Ls[2]
                if mx > best_plane:
                    best_plane, best_dir, nplanes_of_best = mx, (x, y, z), npl
    return dict(B=B, n=n, N=Nst, s=s, rho=Nst / (B * B),
                B_dir_max=int(MIN.get(Nst, 0)),
                B_plane=best_plane, best_dir=best_dir, planes_of_best=nplanes_of_best,
                n13=n ** (1. / 3), n23=n ** (2. / 3),
                ratio_1_3=best_plane / n ** (1. / 3),
                ratio_2_3=best_plane / n ** (2. / 3),
                formula=(B - s / math.sqrt(3)) ** 2 / (math.sqrt(3) * s),
                nB_half_over_n43=math.sqrt(best_plane) / n ** (1. / 3))


if __name__ == "__main__":
    rows = [measure(B) for B in (12, 16, 20, 24, 30, 40)]
    for r in rows:
        print("B=%2d n=%7d N=%6d s=%6.2f | B_plane=%5d dir%s planes=%5d | "
              "B/n^1/3=%.2f  B/n^2/3=%.4f  formula=%.1f | n*B^1/2 / n^4/3=%.4f"
              % (r["B"], r["n"], r["N"], r["s"], r["B_plane"], r["best_dir"],
                 r["planes_of_best"], r["ratio_1_3"], r["ratio_2_3"], r["formula"],
                 r["nB_half_over_n43"]))
    json.dump(rows, open(os.path.join(OUT, "b_term_evidence.json"), "w"), indent=1)
    print("wrote", os.path.join(OUT, "b_term_evidence.json"))
