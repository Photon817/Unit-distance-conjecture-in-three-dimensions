#!/usr/bin/env python3
"""WP5m(b) -- large-scale shape comparison for Psi.

For an O_h-symmetric lattice body A = 1_K on [0,B)^3 we get the direction
multiplicity *exactly* by autocorrelation:

    r_v = # { p : p in K, p+v in K } = C(v),   C = irfftn(|rfftn(A)|^2)

and then, using the orbit 0<=x<=y<=z with alpha = #unoriented directions in the
signed-permutation orbit,

    U(N) = sum_orbit alpha * C(x,y,z),   D(N) = sum_{C>0} alpha,
    eps = U/(D n),  D* = D/(n^{1/3}L),  lam = U/(n^{4/3}L),  Psi = (D U^2)^{1/3}/(nL).

This makes the *whole* N spectrum of a body of ~10^5-10^6 points exact in seconds,
so the question "is the cube the best shape for Psi?" becomes testable.
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = HERE


def ll(n):
    return math.log(math.log(n)) if n > math.e else 1.0


def orbit_alpha(x, y, z):
    m = 6 if x == y == z else (2 if (x == y or y == z or x == z) else 1)
    nz = (x > 0) + (y > 0) + (z > 0)
    return (6 // m) * (2 ** nz) // 2


def body(kind, B):
    a = np.arange(B, dtype=np.float64)
    X, Y, Z = np.meshgrid(a, a, a, indexing="ij")
    c = (B - 1) / 2.0
    rx, ry, rz = X - c, Y - c, Z - c
    r2 = rx * rx + ry * ry + rz * rz
    r = B / 2.0
    if kind == "box":
        return np.ones((B, B, B), np.float64)
    if kind == "ball":
        return (r2 <= r * r).astype(np.float64)
    if kind == "octahedron":
        return ((np.abs(rx) + np.abs(ry) + np.abs(rz)) <= 0.75 * r).astype(np.float64)
    if kind == "shell":
        return ((r2 <= r * r) & (r2 >= (0.72 * r) ** 2)).astype(np.float64)
    if kind == "plate":
        return ((np.abs(rz) <= 0.16 * r) & (r2 <= r * r)).astype(np.float64)
    if kind == "ball_cyl":
        return (((rx * rx + ry * ry) <= (0.72 * r) ** 2) & (np.abs(rz) <= 0.42 * r)).astype(np.float64)
    if kind == "ellipsoid":
        return (((rx / (0.9 * r)) ** 2 + (ry / (0.9 * r)) ** 2 + (rz / (0.45 * r)) ** 2) <= 1).astype(np.float64)
    raise ValueError(kind)


def run(kind, B, rho_max=0.62):
    A = body(kind, B)
    n = int(A.sum())
    if n < 100:
        return None
    L = 2 * B
    F = np.fft.rfftn(A, s=(L, L, L))
    C = np.fft.irfftn(F.real ** 2 + F.imag ** 2, s=(L, L, L))
    Ci = np.rint(C).astype(np.int64)
    Nmax = int(rho_max * 3.0 * (B - 1) ** 2)
    R = int(math.isqrt(Nmax))
    # orbits 0<=x<=y<=z, x^2+y^2+z^2<=Nmax
    uniqN, U, D = {}, {}, {}
    for x in range(R + 1):
        x2 = x * x
        for y in range(x, R + 1):
            s2 = x2 + y * y
            if s2 > Nmax:
                break
            zmax = min(R, math.isqrt(Nmax - s2))
            for z in range(y, zmax + 1):
                N = s2 + z * z
                a = orbit_alpha(x, y, z)
                r = int(Ci[x, y, z])
                U[N] = U.get(N, 0) + a * r
                if r > 0:
                    D[N] = D.get(N, 0) + a
    best = None
    best_lam = None
    Lg = ll(n)
    for N in U:
        if N == 0 or N not in D:
            continue
        u, d = U[N], D[N]
        psi = (d * u * u) ** (1.0 / 3.0) / (n * Lg)
        lam = u / (n ** (4.0 / 3.0) * Lg)
        if best is None or psi > best["psi"]:
            best = dict(psi=psi, N=N, U=u, D=d, lam=lam,
                        dstar=d / (n ** (1.0 / 3.0) * Lg), eps=u / (d * n),
                        rho=N / (B * B))
        if best_lam is None or lam > best_lam["lam_max"]:
            best_lam = dict(lam_max=lam, N_lam=N, psi_at_lam=psi,
                            eps_at_lam=u / (d * n),
                            dstar_at_lam=d / (n ** (1.0 / 3.0) * Lg), rho_lam=N / (B * B))
    if best is not None:
        best.update(best_lam or {})
    return dict(kind=kind, B=B, n=n, rho_max=rho_max, **(best or {}))


def main():
    kinds = ["box", "ball", "ellipsoid", "octahedron", "shell", "plate", "ball_cyl"]
    rows = []
    for B in (48, 64, 96, 128):
        for k in kinds:
            try:
                r = run(k, B)
            except MemoryError:
                print("  (memory)", k, B)
                continue
            if r is None:
                continue
            rows.append(r)
            print("%-11s B=%3d n=%7d N*=%6d rho=%.3f U=%8d D=%4d eps=%.3f "
                  "lam=%.4f lam_max=%.4f D*=%.2f PSI=%.4f"
                  % (k, B, r["n"], r["N"], r["rho"], r["U"], r["D"], r["eps"],
                     r["lam"], r.get("lam_max", 0), r["dstar"], r["psi"]))
    json.dump(rows, open(os.path.join(OUT, "psi_shape_evidence.json"), "w"), indent=1)
    print("\nTOP:")
    for r in sorted(rows, key=lambda t: -t["psi"])[:10]:
        print("  PSI=%.4f  %-11s B=%3d n=%7d rho=%.3f eps=%.3f lam=%.4f D*=%.2f"
              % (r["psi"], r["kind"], r["B"], r["n"], r["rho"], r["eps"], r["lam"], r["dstar"]))
    print("wrote", os.path.join(OUT, "psi_shape_evidence.json"))


if __name__ == "__main__":
    main()
