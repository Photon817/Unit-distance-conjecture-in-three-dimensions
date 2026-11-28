#!/usr/bin/env python3
"""37 -- large-scale check of C82: is the fcc-ball lambda advantage real?

Background (36号 §3 / C82): small-n exact integer search found fcc ball
lambda=1.0506 at B=12,n=459 vs cubic ball 0.7831, flagged MEASURED_UNVERIFIED
("n<500 in loglog transient, needs scaling check").

Theory (this file's §1):  because x^2 == x (mod 2), the D3=fcc theta decomposition
    r_D3(N) = (r_3(N) + (-1)^N r_3(N)) / 2
gives r_D3(N)=r_3(N) for N even and 0 for N odd.  The fcc ball keeps HALF the
points of the Z^3 ball but ALL the even-N representations, so
    U_fcc ~ U_cube/2,  n_fcc ~ n_cube/2,  loglog ratio -> 1
    ==> lambda_fcc / lambda_cube ~ 2^(4/3)/2 = 2^(1/3) ~ 1.2599.
So the observed 1.34 at n<500 is this geometric factor plus boundary/loglog
transient, NOT a new lower-bound constant beyond 29号's 1.4686 scaling.

This probe computes the EXACT whole-N spectrum by FFT autocorrelation
(same engine as psi_shape_probe.py) for cubic/fcc/bcc balls at n up to ~1e6,
and measures whether lambda_fcc/lambda_cube -> 2^(1/3) or decays.

Scope: L1/L2 exact lattice computation.  No L2->L0 claim.  The upper bound
n^(295/197+eps) and Psi<=C are untouched.
"""
import argparse
import json
import math
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = HERE

SCALES = [48, 64, 96, 128]
KINDS = ["cubic_ball", "fcc_ball", "bcc_ball"]


def ll(n):
    return math.log(math.log(n)) if n > math.e else 1.0


def orbit_alpha(x, y, z):
    m = 6 if x == y == z else (2 if (x == y or y == z or x == z) else 1)
    nz = (x > 0) + (y > 0) + (z > 0)
    return (6 // m) * (2 ** nz) // 2


def body(kind, B):
    """Exact 0/1 indicator on the integer grid, centred at (B//2,B//2,B//2)."""
    a = np.arange(B, dtype=np.int64)
    X = a[:, None, None] - (B // 2)
    Y = a[None, :, None] - (B // 2)
    Z = a[None, None, :] - (B // 2)
    r2 = X * X + Y * Y + Z * Z
    R = B / 2.0
    ball = r2 <= R * R
    if kind == "cubic_ball":
        A = ball
    elif kind == "fcc_ball":
        A = ball & (((X + Y + Z) & 1) == 0)
    elif kind == "bcc_ball":
        A = ball & ((X & 1) == (Y & 1)) & ((Y & 1) == (Z & 1))
    else:
        raise ValueError(kind)
    return A.astype(np.float64)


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
    Rv = int(math.isqrt(Nmax))
    U, D = {}, {}
    for x in range(Rv + 1):
        x2 = x * x
        for y in range(x, Rv + 1):
            s2 = x2 + y * y
            if s2 > Nmax:
                break
            zmax = min(Rv, math.isqrt(Nmax - s2))
            for z in range(y, zmax + 1):
                N = s2 + z * z
                if N == 0:
                    continue
                a = orbit_alpha(x, y, z)
                r = int(Ci[x, y, z])
                if r:
                    U[N] = U.get(N, 0) + a * r
                    D[N] = D.get(N, 0) + a
    Lg = ll(n)
    best_lam = None
    best_psi = None
    for N in U:
        u, d = U[N], D[N]
        lam = u / (n ** (4.0 / 3.0) * Lg)
        psi = (d * u * u) ** (1.0 / 3.0) / (n * Lg)
        if best_lam is None or lam > best_lam["lambda_"]:
            best_lam = dict(lambda_=lam, N=N, U=u, D=d,
                            eps=u / (d * n), dstar=d / (n ** (1 / 3) * Lg),
                            psi_at_lam=psi, rho=N / (B * B))
        if best_psi is None or psi > best_psi["psi"]:
            best_psi = dict(psi=psi, N_psi=N, lam_at_psi=lam)
    out = dict(kind=kind, B=B, n=n, loglog=Lg, **best_lam)
    out.update(best_psi)
    return out


def small_verify():
    """Cross-check FFT engine against construction_search.py brute force at B=12."""
    rows = []
    for kind in ("cubic_ball", "fcc_ball"):
        r = run(kind, 12)
        rows.append(r)
        print("%-12s B=12 n=%d N*=%d U=%d lambda=%.4f" %
              (kind, r["n"], r["N"], r["U"], r["lambda_"]))
    print("reference (construction_search.py): cubic n=925 lambda=0.7831; "
          "fcc n=459 lambda=1.0506 (N=26, restricted ns)")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true", help="B=12 cross-check")
    ap.add_argument("--scales", default="48,64,96,128")
    args = ap.parse_args()
    if args.verify:
        small_verify()
        return
    scales = [int(s) for s in args.scales.split(",")]
    rows = []
    for B in scales:
        by_kind = {}
        for k in KINDS:
            try:
                r = run(k, B)
            except MemoryError:
                print("  (memory)", k, B)
                continue
            if r is None:
                continue
            by_kind[k] = r
            rows.append(r)
            print("B=%3d %-12s n=%7d N*=%6d rho=%.3f U=%9d D=%5d "
                  "eps=%.3f lam=%.4f D*=%.2f Psi=%.4f" %
                  (B, k, r["n"], r["N"], r["rho"], r["U"], r["D"],
                   r["eps"], r["lambda_"], r["dstar"], r["psi"]))
        if "cubic_ball" in by_kind and "fcc_ball" in by_kind:
            c, f = by_kind["cubic_ball"], by_kind["fcc_ball"]
            ratio = f["lambda_"] / c["lambda_"]
            pred = 2 ** (1 / 3)
            print("  --> lambda_fcc/lambda_cube = %.4f  (theory 2^(1/3)=%.4f, "
                  "deviation %+.1f%%)" % (ratio, pred, 100 * (ratio / pred - 1)))
    d = {
        "scope": "L1/L2 exact FFT autocorrelation of lattice-ball truncations; "
                 "whole-N spectrum; NOT an L0 theorem; upper bound untouched",
        "identity": "r_D3(N)=r_3(N) for N even, 0 for N odd "
                    "(from x^2==x mod 2 in theta parity decomposition)",
        "prediction": "lambda_fcc/lambda_cube -> 2^(1/3)=1.2599; "
                      "fcc advantage is geometric (half points, same even-N reps), "
                      "NOT a new Chowla input beyond 29号",
        "rows": rows,
    }
    path = os.path.join(OUT, "fcc_lambda_evidence.json")
    json.dump(d, open(path, "w"), indent=1)
    print("wrote", path)


if __name__ == "__main__":
    main()
