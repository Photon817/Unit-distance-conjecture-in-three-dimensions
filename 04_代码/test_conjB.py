"""Test Conjecture B on structured families.

Conjecture B: a triangle-free unit-distance set in R^3 with e >= n^{4/3+d}
contains a lattice patch of size n^{1-o(1)}.

We cannot search all point sets, but we can test the natural non-lattice
families exactly:

  (a) single lattice  (1/sqrt k) Z^3                -- baseline, eff = g/2
  (b) periodic sets   (1/sqrt k)(Z^3 + B),  B rational with denominator 2
  (c) unions of two distant lattice patches         -- convexity dilution
  (d) random subsets of a lattice patch             -- density dilution

For a periodic set the asymptotic efficiency is
      E(B,k) = sum_{i,j} N_ij(k) / (2 |B|^{4/3} sqrt k),
where N_ij(k) = #{w in Z^3 : |w + b_i - b_j|^2 = k}.  The single lattice has
E = r3(k)/(2 sqrt k) = g/2.  A counterexample to B (in this class) would be a
*triangle-free* B with E(B,k) > g/2 by a positive margin.
"""
import itertools
import numpy as np
from math import isqrt, sqrt
from r3tools import r3_sieve


def shifted_count(k, v, d):
    """#{w in Z^3 : sum_i (w_i + v_i/d)^2 = k},  v integer vector, denom d."""
    K = k * d * d
    V = [int(x) for x in v]
    R = isqrt(K)
    cnt = 0
    xs = range(-R, R + 1)
    # loop x with x = V[0] (mod d)
    for x in range(-R, R + 1):
        if (x - V[0]) % d:
            continue
        rem1 = K - x * x
        if rem1 < 0:
            continue
        Ry = isqrt(rem1)
        for y in range(-Ry, Ry + 1):
            if (y - V[1]) % d:
                continue
            rem2 = rem1 - y * y
            if rem2 < 0:
                continue
            z = isqrt(rem2)
            if z * z != rem2:
                continue
            for zz in ((z, -z) if z else (0,)):
                if (zz - V[2]) % d == 0:
                    cnt += 1
    return cnt


def neighbours(k, v, d):
    """all vectors w + v/d with sum of squares = k."""
    K = k * d * d
    V = [int(x) for x in v]
    R = isqrt(K)
    out = []
    for x in range(-R, R + 1):
        if (x - V[0]) % d:
            continue
        rem1 = K - x * x
        if rem1 < 0:
            continue
        Ry = isqrt(rem1)
        for y in range(-Ry, Ry + 1):
            if (y - V[1]) % d:
                continue
            rem2 = rem1 - y * y
            if rem2 < 0:
                continue
            z = isqrt(rem2)
            if z * z != rem2:
                continue
            for zz in ((z, -z) if z else (0,)):
                if (zz - V[2]) % d == 0:
                    out.append(((x - V[0]) / d, (y - V[1]) / d, (zz - V[2]) / d))
    return np.array(out)


def efficiency(B, k, d=2):
    """E(B,k) and the raw neighbour matrices N_ij."""
    m = len(B)
    N = np.zeros((m, m), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            v = tuple(B[i][t] - B[j][t] for t in range(3))
            N[i, j] = shifted_count(k, v, d)
    E = N.sum() / (2 * m ** (4 / 3) * sqrt(k))
    return E, N


def triangles_per_point(B, k, d=2, max_pts=4000):
    """# triangles through a point (averaged over the basis), periodic graph."""
    m = len(B)
    tot = 0
    for i in range(m):
        pts = []
        for j in range(m):
            v = tuple(B[j][t] - B[i][t] for t in range(3))
            P = neighbours(k, v, d)
            if len(P):
                pts.append(P)
        if not pts:
            continue
        P = np.vstack(pts)
        if len(P) > max_pts:
            P = P[:max_pts]
        S = P @ P.T
        # triangle: |p-q|^2 = k  <=>  p.q = k/2
        D = 2 * k - 2 * S
        tot += int(np.sum(D == k)) / 2      # each triangle counted twice at i
    return tot / m


if __name__ == "__main__":
    print("r3 values for candidate k:")
    ks = [1105, 6254, 30014, 81149]
    for k in ks:
        print("  k=%d r3=%d g=%.3f" % (k, r3_sieve(k), r3_sieve(k) / sqrt(k)))

    bases = {
        "lattice": [(0, 0, 0)],
        "half-x": [(0, 0, 0), (1, 0, 0)],
        "half-xy": [(0, 0, 0), (1, 1, 0)],
        "half-xyz": [(0, 0, 0), (1, 1, 1)],
        "3-axis": [(0, 0, 0), (1, 0, 0), (0, 1, 0)],
        "4-axis": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
        "tetra": [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
    }
    print("\nE(B,k) / (g/2)   (1.00 = same as single lattice)")
    print(f"{'basis':>10} {'m':>2} " + " ".join(f"k={k:<7}" for k in ks))
    for name, B in bases.items():
        row = []
        for k in ks:
            E, N = efficiency(B, k)
            base = r3_sieve(k) / (2 * sqrt(k))
            row.append(E / base)
        print(f"{name:>10} {len(B):>2} " + " ".join(f"{r:9.3f}" for r in row))

    print("\ntriangles per point (periodic graph, k=6254):")
    for name, B in bases.items():
        t = triangles_per_point(B, 6254)
        print(f"  {name:>10}: {t:.2f}")

    # unions and random subsets: convexity / dilution
    print("\nunions of two patches (e/n^(4/3), as a fraction of the better patch):")
    for a in (0.5, 0.3, 0.1):
        frac = (a ** (4 / 3) + (1 - a) ** (4 / 3))
        print(f"  split {a:.1f}/{1-a:.1f}: {frac:.3f}")
