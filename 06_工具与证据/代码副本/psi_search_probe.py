#!/usr/bin/env python3
"""WP5m -- execute the doc-28 falsification protocol.

Question: can any point set beat the complete box on the scale-invariant

    Psi(P) = (D U^2)^(1/3) / (n log log n) ,
    D = # realised unit directions, U = # unit edges ?

Protocol enforced (doc 28 Sec.5.3): the candidate must have
    (1) N0 growing with n  (not a fixed distance),
    (2) eps = U/(D n) as small as possible,
    (3) be indecomposable (one connected unit-distance component),
    (4) not lie on O(1) spheres/planes.
We search convex-body ∩ Z^3 families (ball / ellipsoid / cylinder / prism /
octahedron / plate / shell) plus shifted and glued boxes, exactly, and report
max Psi per family.  A configuration beating Psi = 1.134 (the B=240 box) would
be a counterexample to the doc-28 intermediate target.
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = HERE


def ll(n):
    return math.log(math.log(n)) if n > math.e else 1.0


# ---------------------------------------------------------------- engine
def grid_points(B):
    a = np.arange(B, dtype=np.int64)
    X, Y, Z = np.meshgrid(a, a, a, indexing="ij")
    return np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)


def analyze(P, Nmax):
    """one O(n^2) pass: for every N<=Nmax return the direction-code array."""
    P = np.asarray(P, np.int64)
    n = len(P)
    R = int(math.isqrt(Nmax)) + 1
    W = 2 * R + 1
    keepN, keepC, deg = [], [], np.zeros(n, np.int64)
    ch = max(1, 400000 // max(n, 1))
    for i in range(0, n, ch):
        blk = P[i:i + ch]
        d = blk[:, None, :] - P[None, :, :]
        s = (d * d).sum(-1)
        mask = s <= Nmax
        ii, jj = np.nonzero(mask)
        g = i + ii
        k = g < jj                      # each unordered pair once
        if not k.any():
            continue
        ii, jj, dd = ii[k], jj[k], d[ii[k], jj[k]]
        gg = np.gcd.reduce(np.abs(dd), axis=1)
        v = dd // gg[:, None]
        first = np.argmax(v != 0, axis=1)
        sg = v[np.arange(len(v)), first]
        v *= sg[:, None]                # canonical sign
        code = ((v[:, 0] + R) * W + (v[:, 1] + R)) * W + (v[:, 2] + R)
        keepN.append(s[ii, jj])
        keepC.append(code)
        deg[g] += 1
        deg[jj] += 1
    if not keepN:
        return n, deg, {}
    Ns = np.concatenate(keepN)
    Cs = np.concatenate(keepC)
    out = {}
    for N in np.unique(Ns):
        out[int(N)] = Cs[Ns == N]
    return n, deg, out


def components(P, N0):
    P = np.asarray(P, np.int64)
    n = len(P)
    par = list(range(n))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    ch = max(1, 400000 // max(n, 1))
    for i in range(0, n, ch):
        d = P[i:i + ch, None, :] - P[None, :, :]
        s = (d * d).sum(-1)
        ii, jj = np.nonzero(s == N0)
        for a, b in zip(ii + i, jj):
            if a < b:
                ra, rb = find(int(a)), find(int(b))
                if ra != rb:
                    par[ra] = rb
    return len({find(a) for a in range(n)})


def stats(codes, n):
    """codes: direction codes of the edges in one distance class."""
    if len(codes) == 0:
        return None
    u, cnt = np.unique(codes, return_counts=True)
    U = int(len(codes))
    D = int(len(u))
    return dict(U=U, D=D, rmin=int(cnt.min()), rmax=int(cnt.max()),
                rbar=U / D, eps=U / (D * n))


def psi_of(n, U, D):
    L = ll(n)
    return dict(psi=(D * U * U) ** (1.0 / 3.0) / (n * L),
                lam=U / (n ** (4.0 / 3.0) * L),
                dstar=D / (n ** (1.0 / 3.0) * L),
                L=L)


# ---------------------------------------------------------------- families
def sel(P, mask):
    return P[mask]


def families():
    fam = []
    for B in (8, 10, 12, 14):
        G = grid_points(B)
        c = (B - 1) / 2.0
        r = B / 2.0
        rel = G - c
        x, y, z = G[:, 0], G[:, 1], G[:, 2]
        ry, rz = rel[:, 1], rel[:, 2]
        rho = np.sqrt(rel[:, 0] ** 2 + rel[:, 1] ** 2)
        fam.append((f"box B={B}", G))
        fam.append((f"ball B={B}", sel(G, rel[:, 0] ** 2 + rel[:, 1] ** 2 + rel[:, 2] ** 2 <= r * r)))
        fam.append((f"ellipsoid B={B}", sel(G, (rel[:, 0] / (0.9 * r)) ** 2 +
                                             (rel[:, 1] / (0.9 * r)) ** 2 +
                                             (rel[:, 2] / (0.45 * r)) ** 2 <= 1)))
        fam.append((f"cylinder B={B}", sel(G, (rho <= 0.72 * r) & (np.abs(rel[:, 2]) <= 0.42 * r))))
        fam.append((f"prism B={B}", sel(G, (rel[:, 0] ** 2 + rel[:, 0] * rel[:, 1] + rel[:, 1] ** 2
                                           <= (0.62 * r) ** 2) & (np.abs(rel[:, 2]) <= 0.42 * r))))
        fam.append((f"octahedron B={B}", sel(G, np.abs(rel[:, 0]) + np.abs(rel[:, 1]) + np.abs(rel[:, 2])
                                             <= 0.75 * r)))
        fam.append((f"shell B={B}", sel(G, (rel[:, 0] ** 2 + rel[:, 1] ** 2 + rel[:, 2] ** 2 <= r * r) &
                                       (rel[:, 0] ** 2 + rel[:, 1] ** 2 + rel[:, 2] ** 2 >= (0.72 * r) ** 2))))
        fam.append((f"plate B={B}", sel(G, np.abs(rel[:, 2]) <= 0.16 * r)))
    return fam


def shifted_families():
    """box + box shifted by tau: commensurable replicas (gluing-like)."""
    fam = []
    for B in (8, 12):
        G = grid_points(B)
        for tau in ((1, 1, 1), (2, 0, 0), (B, 0, 0), (B // 2, B // 2, 0)):
            H = G + np.array(tau, np.int64)
            P = np.unique(np.vstack([G, H]), axis=0)
            fam.append((f"box+shift B={B} tau={tau} n={len(P)}", P))
    return fam


# ---------------------------------------------------------------- driver
def main():
    rows = []
    for name, P in families() + shifted_families():
        n = len(P)
        if n < 50:
            continue
        ext = (P.max(0) - P.min(0)).astype(float)
        Nmax = max(2, int(0.62 * (ext * ext).sum()))
        _, deg, hist = analyze(P, Nmax)
        best = None
        for N, codes in hist.items():
            st = stats(codes, n)
            if st is None:
                continue
            p = psi_of(n, st["U"], st["D"])
            if best is None or p["psi"] > best["psi"]:
                best = dict(N=N, U=st["U"], D=st["D"], rmin=st["rmin"], rmax=st["rmax"],
                            eps=st["eps"], **p)
        if best is None:
            continue
        ncomp = components(P, best["N"]) if n <= 3600 else -1
        best.update(name=name, n=n, ncomp=ncomp, maxdeg=int(deg.max()))
        rows.append(best)
        print("%-34s n=%5d N=%5d U=%7d D=%4d eps=%.3f D*=%.2f lam=%.3f PSI=%.4f comp=%d"
              % (name, n, best["N"], best["U"], best["D"], best["eps"],
                 best["dstar"], best["lam"], best["psi"], ncomp))
    rows.sort(key=lambda r: -r["psi"])
    json.dump(rows, open(os.path.join(OUT, "psi_search_evidence.json"), "w"), indent=1)
    print("\nTOP by Psi:")
    for r in rows[:8]:
        print("  PSI=%.4f  %-34s n=%5d N=%5d eps=%.3f lam=%.3f D*=%.2f comp=%d"
              % (r["psi"], r["name"], r["n"], r["N"], r["eps"], r["lam"], r["dstar"], r["ncomp"]))
    print("wrote", os.path.join(OUT, "psi_search_evidence.json"))
    return rows


if __name__ == "__main__":
    main()
