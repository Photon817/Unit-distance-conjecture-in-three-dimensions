"""Geometry of the sphere lattice-point set and exact unit-distance counts.

Key facts checked:
  * the r3(n) lattice points on the sphere |w|^2 = n have pairwise squared
    distances *always even* (since |u-v|^2 = 2n - 2 u.v), so no two of them
    are at distance 1: the sphere is "unit-chord-free" (the graph is
    triangle-free).
  * after rescaling the lattice by 1/sqrt(n), unit distance = |w|^2 = n, i.e.
    u.v = n/2.  For odd n this has no solution -> 0 unit chords on the sphere.
  * the true unit-distance count in a cube [0,L]^3 is
        E(L) = 1/2 * sum_{w: |w|^2=n} prod_i (L+1-|w_i|),
    and with L ~ sqrt(n), N = (L+1)^3, one has E/N^{4/3} ~ g/2.
"""
import itertools
import numpy as np
from math import isqrt, pi, log
from r3tools import r3_sieve


def sphere_points_all(n):
    X = isqrt(n)
    pts = set()
    for x in range(X + 1):
        rem = n - x * x
        ys = np.arange(isqrt(rem) + 1)
        z2 = rem - ys * ys
        zs = np.rint(np.sqrt(z2)).astype(np.int64)
        ok = zs * zs == z2
        for y, z in zip(ys[ok], zs[ok]):
            y = int(y); z = int(z)
            for a, b, c in set(itertools.permutations((x, y, z))):
                for sa in (1, -1):
                    for sb in (1, -1):
                        for sc in (1, -1):
                            pts.add((a * sa, b * sb, c * sc))
    return np.array(sorted(pts), dtype=np.int64)


def unit_chords_bruteforce(pts, n):
    """# unordered pairs u,v with |u-v|^2 = n  (= unit chord after scaling)."""
    cnt = 0
    P = pts.astype(np.int64)
    S = P @ P.T
    iu = np.triu_indices(len(P), 1)
    cnt = int(np.sum(2 * n - 2 * S[iu] == n))
    return cnt


def cube_edges(pts, n, L):
    w = L + 1 - np.abs(pts)
    ordered = int(np.sum(w[:, 0] * w[:, 1] * w[:, 2]))
    N = (L + 1) ** 3
    return ordered // 2, N


if __name__ == "__main__":
    for n in [2309, 30029, 510509, 9699689]:
        r3 = r3_sieve(n)
        pts = sphere_points_all(n)
        assert len(pts) == r3, (len(pts), r3)
        g = r3 / isqrt(n)
        err = abs(g - r3 / np.sqrt(n))
        print(f"\nn={n}  r3={r3}  g=r3/sqrt(n)={r3/np.sqrt(n):.4f}  "
              f"#pts={len(pts)}")
        # parity check: all squared distances even
        if len(pts) <= 3000:
            S = pts @ pts.T
            D = 2 * n - 2 * S
            D = D[np.triu_indices(len(pts), 1)]
            print("  min squared distance:", int(D.min()) if D.size else None,
                  " all even:", bool(np.all(D % 2 == 0)),
                  " #unit chords (|u-v|^2=n):", int(np.sum(D == n)))
        else:
            print("  n odd -> u.v=n/2 impossible -> 0 unit chords (parity)")
        for c in (1, 2, 4):
            L = c * isqrt(n)
            E, N = cube_edges(pts, n, L)
            print(f"  L={c}*sqrt(n): N={N:.3e}  E={E:.4e}  "
                  f"E/N^(4/3)={E/N**(4/3):.4f}   g/2={g/2:.4f}")
