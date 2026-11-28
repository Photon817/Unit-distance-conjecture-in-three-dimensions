#!/usr/bin/env python3
"""WP5l / doc 28 -- the scale-invariant direction norm.

    Psi(P) := ( D(P) * U(P)^2 )^(1/3) / ( n * log log n )

Two one-line facts (proved in 28_方向数范数与稠密核.md):

  (i)  U = sum_v r_v <= D * n  (a realised unit direction carries at most n edges)
       hence  U <= Psi * n^(4/3) * loglog n.
  (ii) if U <= C n^(4/3) L  and  D <= U  then  Psi <= C.

Therefore
       f_3(n) = O(n^(4/3) log log n)   <=>   sup_P Psi(P) < infinity ,
and in particular the single assertion

       D*_high :  D(P) <= C n^(1/3) loglog n

ALONE already implies the conjecture (no S1_low needed).

This script does an exact closed-form sweep of the complete box family
[0,B)^3 (all N, no window) and reports, for every B:
  * the maximiser of Psi, of lambda = U/(n^4/3 L) and of D/(n^1/3 L);
  * min_v r_v / n  versus the provable bound (1-sqrt(rho))^3  (theorem A of doc 28);
  * S1_low(tau) with tau = n^(1/3) L  (should be exactly 0 on the whole box family).

Outputs  ../../28_data_direction_norm.csv , direction_norm_summary.json and a plot.
"""
import json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = HERE


def ll(n):
    return math.log(math.log(n)) if n > math.e else 1.0


def orbit_alpha(x, y, z):
    """number of *unordered* directions {+-v} in the signed-permutation orbit."""
    m = 1
    if x == y == z:
        m = 6
    elif x == y or y == z or x == z:
        m = 2
    # perms = 6/m ; signs = 2^(#nonzero) ; alpha = perms*signs/2
    nz = (x > 0) + (y > 0) + (z > 0)
    perms = 6 // m
    return perms * (2 ** nz) // 2


def sweep(B):
    """exact closed-form sweep of the complete box, returns per-N aggregates."""
    n = B ** 3
    L = ll(n)
    tau = n ** (1.0 / 3.0) * L
    D, U, Q, MIN, S1 = {}, {}, {}, {}, {}
    for x in range(B):
        bx = B - x
        for y in range(x, B):
            bxy = bx * (B - y)
            for z in range(y, B):
                N = x * x + y * y + z * z
                if N == 0:
                    continue
                a = orbit_alpha(x, y, z)
                w = bxy * (B - z)
                D[N] = D.get(N, 0) + a
                U[N] = U.get(N, 0) + a * w
                Q[N] = Q.get(N, 0) + a * w * w
                if N not in MIN or w < MIN[N]:
                    MIN[N] = w
                if w < tau:
                    S1[N] = S1.get(N, 0) + a * w
    return n, L, tau, D, U, Q, MIN, S1


def brute(B, N):
    """independent O(n^2) recomputation for small B: exact D, U, min r_v."""
    pts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    cnt = {}
    for p in pts:
        for q in pts:
            if p == q:
                continue
            dx, dy, dz = q[0] - p[0], q[1] - p[1], q[2] - p[2]
            if dx * dx + dy * dy + dz * dz != N:
                continue
            g = math.gcd(math.gcd(abs(dx), abs(dy)), abs(dz))
            u = (dx // g, dy // g, dz // g)
            v = u
            for c in v:
                if c:
                    if c < 0:
                        v = (-v[0], -v[1], -v[2])
                    break
            if u != v:      # keep only the canonical orientation of each edge
                continue
            cnt[v] = cnt.get(v, 0) + 1
    U = sum(cnt.values())
    return len(pts), len(cnt), U, min(cnt.values())


def main():
    Bs = [int(t) for t in sys.argv[1:]] or [10, 20, 30, 40, 50, 60, 80, 100, 120, 160, 200]
    rows = []
    for B in Bs:
        n, L, tau, D, U, Q, MIN, S1 = sweep(B)
        psi_vals = []
        for N in U:
            d, u = D[N], U[N]
            lam = u / (n ** (4.0 / 3.0) * L)
            ds = d / (n ** (1.0 / 3.0) * L)
            psi = (d * u * u) ** (1.0 / 3.0) / (n * L)
            psi_vals.append((psi, N, lam, ds))
        psi_vals.sort(reverse=True)
        psi, Npsi, lam_at, ds_at = psi_vals[0]
        lam_max = max(psi_vals, key=lambda t: t[2])
        ds_max = max(psi_vals, key=lambda t: t[3])
        # extremal N by U (the WP2 object)
        Nex = max(U, key=lambda k: U[k])
        rho = Nex / (B * B)
        bound = (1.0 - math.sqrt(rho)) ** 3
        row = dict(
            B=B, n=n, N_best=Npsi,
            psi=psi, lam_at_psi=lam_at, dstar_at_psi=ds_at,
            N_lammax=lam_max[1], lam_max=lam_max[2], psi_at_lammax=lam_max[0],
            dstar_at_lammax=lam_max[3],
            N_dstarmax=ds_max[1], dstar_max=ds_max[3], psi_at_dstarmax=ds_max[0],
            lam_at_dstarmax=ds_max[2],
            N_extremal=Nex, rho=rho,
            lam_extremal=U[Nex] / (n ** (4.0 / 3.0) * L),
            dstar_extremal=D[Nex] / (n ** (1.0 / 3.0) * L),
            psi_extremal=(D[Nex] * U[Nex] ** 2) ** (1.0 / 3.0) / (n * L),
            minr_over_n=MIN[Nex] / n, bound_1_sqrt_rho_cubed=bound,
            minr_ge_bound=(MIN[Nex] >= bound * n - 1e-9),
            S1_low_all_N=sum(S1.get(N, 0) for N in S1),
            S1_low_extremal=S1.get(Nex, 0),
            S1_low_near_extremal=sum(S1.get(N, 0) for N in U if U[N] >= 0.5 * U[Nex]),
            n_N_with_S1=sum(1 for N in S1 if S1[N] > 0),
            max_rho_with_S1=max((N / (B * B) for N in S1 if S1[N] > 0), default=0.0),
            tau_over_n=tau / n,
            sum_rv2_over_n73L=Q[Nex] / (n ** (7.0 / 3.0) * L),
            U_over_D=U[Nex] / D[Nex],
        )
        rows.append(row)
        print("B=%3d n=%9d | Psi*=%.4f at N=%6d (lam=%.4f D*=%.3f) | lam_max=%.4f  D*_max=%.3f "
              "| extremal rho=%.4f lam=%.4f D*=%.3f Psi=%.4f | minr/n=%.4f >= (1-sqrt rho)^3=%.4f "
              "| S1ext=%d S1near=%d S1all=%d maxrho(S1)=%.3f"
              % (B, n, psi, Npsi, lam_at, ds_at, lam_max[2], ds_max[3],
                 rho, row["lam_extremal"], row["dstar_extremal"], row["psi_extremal"],
                 row["minr_over_n"], bound, row["S1_low_extremal"],
                 row["S1_low_near_extremal"], row["S1_low_all_N"], row["max_rho_with_S1"]))
        assert row["S1_low_extremal"] == 0, (B, row["S1_low_extremal"])
        assert row["S1_low_near_extremal"] == 0, (B, row["S1_low_near_extremal"])

    # --- invariance of Psi under k disjoint similar copies (exact numbers) ---
    inv = []
    for B in (10, 30, 60):
        n, L, tau, D, U, Q, MIN, S1 = sweep(B)
        Nex = max(U, key=lambda k: U[k])
        base = (D[Nex] * U[Nex] ** 2) ** (1.0 / 3.0) / (n * L)
        for k in (2, 4, 8):
            nk = k * n
            Lk = ll(nk)
            pk = (k * D[Nex] * (k * U[Nex]) ** 2) ** (1.0 / 3.0) / (nk * Lk)
            inv.append(dict(B=B, N=Nex, k=k, psi=base, psi_union=pk, ratio=pk / base))
            print("invariance B=%d N=%d k=%d  Psi=%.5f  Psi_union=%.5f  ratio=%.5f"
                  % (B, Nex, k, base, pk, pk / base))

    # --- independent brute-force check of the closed form (small B) ---
    checks = []
    for B, N in ((5, 6), (6, 9), (6, 14), (7, 9), (7, 18)):
        n, L, tau, D, U, Q, MIN, S1 = sweep(B)
        nb, db, ub, minb = brute(B, N)
        ok = (nb == n and db == D[N] and ub == U[N] and minb == MIN[N])
        checks.append(dict(B=B, N=N, closed=(D[N], U[N], MIN[N]), brute=(db, ub, minb), ok=ok))
        print("brute B=%d N=%d closed=(%d,%d,%d) brute=(%d,%d,%d) %s"
              % (B, N, D[N], U[N], MIN[N], db, ub, minb, "OK" if ok else "MISMATCH"))
        assert ok

    json.dump(dict(rows=rows, invariance=inv, brute_checks=checks),
              open(os.path.join(OUT, "direction_norm_summary.json"), "w"), indent=1)
    with open(os.path.join(OUT, "direction_norm_evidence.csv"), "w") as f:
        keys = list(rows[0].keys())
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r[k]) for k in keys) + "\n")
    print("wrote", os.path.join(OUT, "direction_norm_summary.json"))
    return rows


if __name__ == "__main__":
    main()
