#!/usr/bin/env python3
"""WP6v / doc 39 -- spherical autocorrelation and the critical cap estimate.

For a finite P subset R^3, let r(v) be the number of unordered unit edges with
(directed) difference v.  The spherical autocorrelation is the atomic measure

    nu_P = sum_{|v|=1} r(v) delta_v.

This probe computes the following diagnostics on integer configurations:

  * U, D, Q=sum r(v)^2, D_eff=U^2/Q and max r(v);
  * cap mass candidates from a finite search with floating-point tolerance;
  * the ratio to the critical cap-estimate proxy n + n^(3/2) theta^3.

The cap search uses data centres, coordinate poles, a weighted centroid and a
Fibonacci mesh. It is a finite-scale diagnostic. Doc 41 refutes the critical
maximal-cap estimate via a separate planar lift. This probe counts only
cross-layer edges in its two-plane rows. Exact box, star, two-plane and random
controls are checked against independent pairwise enumeration.
"""

import csv
import json
import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = HERE


def canonical(v):
    """Canonical representative of the unoriented line through v."""
    for x in v:
        if x:
            return v if x > 0 else (-v[0], -v[1], -v[2])
    return v


def unit(v):
    s = math.sqrt(sum(x * x for x in v))
    return tuple(x / s for x in v)


def add_dir(table, v, weight):
    v = canonical(v)
    table[v] = table.get(v, 0) + weight


def box_dirs(B, N):
    """Exact direction multiplicities for [0,B)^3 at squared distance N."""
    out = {}
    for x in range(-(B - 1), B):
        wx = B - abs(x)
        for y in range(-(B - 1), B):
            wxy = wx * (B - abs(y))
            for z in range(-(B - 1), B):
                if x * x + y * y + z * z == N:
                    v = (x, y, z)
                    if canonical(v) == v:
                        add_dir(out, v, wxy * (B - abs(z)))
    return out


def star_dirs(N):
    """Odd-N star: centre plus all integer vectors of squared length N."""
    out = {}
    R = math.isqrt(N)
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            for z in range(-R, R + 1):
                if x * x + y * y + z * z == N:
                    v = (x, y, z)
                    if canonical(v) == v:
                        # Both v and -v are present and give distinct hub edges
                        # on the same unoriented line.
                        add_dir(out, v, 2)
    return out


def two_plane_grid_dirs(B, M, k):
    """Two copies of a BxB planar grid at heights 0 and k.

    Cross edges have squared length M+k^2.  Only planar differences of
    squared length M contribute.  The direction cap angle is
    asin(sqrt(M/(M+k^2))).
    """
    out = {}
    for dx in range(-(B - 1), B):
        wx = B - abs(dx)
        for dy in range(-(B - 1), B):
            if dx * dx + dy * dy == M:
                add_dir(out, (dx, dy, k), wx * (B - abs(dy)))
    return out


def brute_points(pts, N):
    """Independent O(n^2) enumeration of unordered pairs at squared length N."""
    cnt = {}
    U = 0
    for i, p in enumerate(pts):
        for q in pts[i + 1:]:
            d = (q[0] - p[0], q[1] - p[1], q[2] - p[2])
            if sum(x * x for x in d) == N:
                add_dir(cnt, d, 1)
                U += 1
    return cnt, U


def brute_box(B, N):
    pts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    return brute_points(pts, N)


def fibonacci_centres(count=192):
    centres = []
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(count):
        z = 1.0 - 2.0 * (i + 0.5) / count
        r = math.sqrt(max(0.0, 1.0 - z * z))
        phi = golden * i
        centres.append((r * math.cos(phi), r * math.sin(phi), z))
    # The mesh never lands exactly on a pole.  Poles are essential for the
    # two-plane controls, whose directions lie in a cap centred at a pole.
    poles = [(0.0, 0.0, 1.0), (0.0, 0.0, -1.0),
             (1.0, 0.0, 0.0), (-1.0, 0.0, 0.0),
             (0.0, 1.0, 0.0), (0.0, -1.0, 0.0)]
    return centres + poles


FIB = fibonacci_centres()


def cap_mass(dirs, centre, theta):
    c = unit(centre)
    cutoff = math.cos(theta)
    total = 0
    for v, w in dirs.items():
        u = unit(v)
        if abs(sum(a * b for a, b in zip(c, u))) >= cutoff - 1e-12:
            total += w
    return total


def max_cap_mass(dirs, theta):
    if not dirs:
        return 0, None
    best = -1
    best_centre = None
    # Every value is an exact, reproducible lower bound for the global maximum.
    # Data centres include all one-direction atoms; poles catch layered families;
    # the weighted centroid and Fibonacci mesh catch some inter-atom centres.
    sx = sy = sz = 0.0
    for v, w in dirs.items():
        u = unit(v)
        sx += w * u[0]
        sy += w * u[1]
        sz += w * u[2]
    centroid_norm = math.sqrt(sx * sx + sy * sy + sz * sz)
    candidates = list(dirs.keys()) + FIB
    if centroid_norm > 1e-15:
        candidates.append((sx / centroid_norm, sy / centroid_norm, sz / centroid_norm))
    for c in candidates:
        m = cap_mass(dirs, c, theta)
        if m > best:
            best, best_centre = m, c
    return best, best_centre


def direction_stats(dirs):
    U = sum(dirs.values())
    D = len(dirs)
    Q = sum(w * w for w in dirs.values())
    return {
        "U": U,
        "D": D,
        "Q": Q,
        "D_eff": (U * U / Q) if Q else 0.0,
        "max_r": max(dirs.values()) if dirs else 0,
        "mean_r": (U / D) if D else 0.0,
    }


def analyse(name, n, dirs, thetas, note=""):
    stats = direction_stats(dirs)
    rows = []
    for theta in thetas:
        mass, centre = max_cap_mass(dirs, theta)
        proxy = n + n ** 1.5 * theta ** 3
        rows.append({
            "config": name,
            "n": n,
            "theta": theta,
            "max_cap_mass": mass,
            "cap_share": mass / stats["U"] if stats["U"] else 0.0,
            "max_cap_over_n": mass / n,
            "critical_proxy": proxy,
            "mass_over_proxy": mass / proxy,
            "cap_centre": centre,
        })
    return {"name": name, "n": n, "note": note, "stats": stats, "caps": rows}


def main():
    # Independent full small-box validation, including impossible distances.
    small_checks = 0
    for B in range(2, 7):
        for N in range(1, 3 * (B - 1) ** 2 + 1):
            exact = box_dirs(B, N)
            brute, brute_u = brute_box(B, N)
            assert exact == brute, (B, N, exact, brute)
            assert sum(exact.values()) == brute_u
            small_checks += 1
    small = box_dirs(4, 3)
    brute, brute_u = brute_box(4, 3)

    # Independent two-plane validation: N=6 has no same-layer representations
    # as a sum of two squares, so every enumerated edge is a cross-layer edge.
    plane_exact = two_plane_grid_dirs(8, 2, 2)
    plane_pts = [(x, y, z) for x in range(8) for y in range(8) for z in (0, 2)]
    plane_brute, plane_u = brute_points(plane_pts, 6)
    assert plane_exact == plane_brute, (plane_exact, plane_brute)
    assert sum(plane_exact.values()) == plane_u

    configs = []
    for B, N in ((8, 59), (12, 131), (16, 251)):
        dirs = box_dirs(B, N)
        configs.append((f"box_B{B}_N{N}", B ** 3, dirs,
                        "full integer box; all directions have multiplicity Theta(n)"))

    dirs = star_dirs(1011)
    star_pts = [(0, 0, 0)] + [(x, y, z)
                              for x in range(-31, 32)
                              for y in range(-31, 32)
                              for z in range(-31, 32)
                              if x * x + y * y + z * z == 1011]
    star_brute, star_u = brute_points(star_pts, 1011)
    assert dirs == star_brute, (dirs, star_brute)
    assert sum(dirs.values()) == star_u
    configs.append(("star_N1011", len(star_pts), dirs,
                    "odd-N star; hub degree r_3(N), U=Theta(n)"))

    # M=1105=5*13*17 has r_2(M)=32; M=32045=5*13*17*29 has r_2(M)=64.
    # With k=B and B large, U/n -> r_2(M)/2 while the containing cap shrinks.
    # The last two cases put every edge inside the critical theta=n^(-1/6).
    for B, M, k in ((20, 65, 50), (30, 1105, 100), (40, 1105, 200),
                    (320, 1105, 320), (3200, 32045, 3200)):
        dirs = two_plane_grid_dirs(B, M, k)
        angle = math.asin(math.sqrt(M / (M + k * k)))
        # The pole-centred cap at this angle must contain every cross edge.
        contained, _ = max_cap_mass(dirs, angle * (1.0 + 1e-9))
        assert contained == sum(dirs.values()), (B, M, k, contained, sum(dirs.values()))
        n = 2 * B * B
        critical_theta = n ** (-1.0 / 6.0)
        if angle < critical_theta:
            critical_mass, _ = max_cap_mass(dirs, critical_theta)
            assert critical_mass == sum(dirs.values()), (B, M, k, critical_mass)
        configs.append((f"two_plane_B{B}_M{M}_k{k}", n, dirs,
                        f"two planar grid copies; all cross directions in cap angle {angle:.6f}"))

    # A reproducible generic integer control, independently checked to have
    # no squared-distance-1 pairs.  This is a null baseline, not a random model
    # for the extremal L0 configurations.
    rng = random.Random(20261127)
    random_pts = set()
    while len(random_pts) < 500:
        random_pts.add(tuple(rng.randint(-10000, 10000) for _ in range(3)))
    random_pts = sorted(random_pts)
    random_dirs, random_u = brute_points(random_pts, 1)
    assert random_u == 0
    configs.append(("random_500", len(random_pts), random_dirs,
                    "generic integer control; exact pairwise check gives U=0"))

    base_thetas = [math.pi, 1.0, 0.5, 0.25, 0.125, 0.0625]
    results = []
    for name, n, dirs, note in configs:
        thetas = list(base_thetas)
        if name.startswith("two_plane"):
            # Include the exact cap angle containing every cross edge.
            B = int(name.split("_B", 1)[1].split("_", 1)[0])
            M = int(name.split("_M", 1)[1].split("_", 1)[0])
            k = int(name.split("_k")[1])
            thetas.append(math.asin(math.sqrt(M / (M + k * k))) * (1.0 + 1e-9))
        thetas.append(n ** (-1.0 / 6.0))
        thetas = sorted(set(round(t, 12) for t in thetas))
        results.append(analyse(name, n, dirs, thetas, note))

    payload = {
        "scope": "L1/L2 exact integer diagnostics; not an L0 upper bound",
        "critical_cap_estimate": "REFUTED (doc 41): planar two-layer lift and Sawin lower bound violate the epsilon-form at theta=n^(-1/6)",
        "literal_linear_cap_estimate": "REFUTED: two-plane family has cross-layer cap contribution/(n+n^(3/2)*theta^3) -> r_2(M)/4 at theta=n^(-1/6)",
        "conditional_exponent": "cap averaging gives the exponent 4/3+eps under the maximal-cap hypothesis, now refuted",
        "two_plane_asymptotic": "k=B, fixed M: n=2B^2, U_cross/n->r_2(M)/2, containing angle<=sqrt(M)/B; r_2(1105)=32, r_2(32045)=64",
        "small_box_check": {"B": 4, "N": 3, "U": brute_u, "ok": True},
        "small_box_checks": small_checks,
        "two_plane_check": {"B": 8, "M": 2, "k": 2, "N": 6, "U": plane_u, "ok": True},
        "star_check": {"N": 1011, "n": len(star_pts), "U": star_u, "ok": True},
        "random_check": {"n": len(random_pts), "N": 1, "U": random_u, "ok": True},
        "cap_search": "lower bound over data centres, coordinate poles, weighted centroid and Fibonacci mesh; not certified global max",
        "results": results,
    }
    with open(os.path.join(OUT, "spherical_autocorrelation_summary.json"), "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=1)

    csv_path = os.path.join(OUT, "spherical_autocorrelation_caps.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        fields = ["config", "n", "U", "D", "Q", "D_eff", "max_r", "theta",
                  "max_cap_mass", "cap_share", "max_cap_over_n", "critical_proxy",
                  "mass_over_proxy"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for res in results:
            s = res["stats"]
            for row in res["caps"]:
                w.writerow({
                    "config": res["name"], "n": res["n"], "U": s["U"], "D": s["D"],
                    "Q": s["Q"], "D_eff": s["D_eff"], "max_r": s["max_r"],
                    "theta": row["theta"], "max_cap_mass": row["max_cap_mass"],
                    "cap_share": row["cap_share"], "max_cap_over_n": row["max_cap_over_n"],
                    "critical_proxy": row["critical_proxy"],
                    "mass_over_proxy": row["mass_over_proxy"],
                })

    for res in results:
        s = res["stats"]
        print(f"{res['name']:28s} n={res['n']:6d} U={s['U']:8d} D={s['D']:5d} "
              f"D_eff={s['D_eff']:9.2f} max_r={s['max_r']:6d}")
        critical_theta = round(res["n"] ** (-1.0 / 6.0), 12)
        for row in res["caps"]:
            if row["theta"] in (math.pi, 0.125, critical_theta):
                print(f"  theta={row['theta']:.6g} cap={row['max_cap_mass']:8d} "
                      f"share={row['cap_share']:.4f} cap/n={row['max_cap_over_n']:.4f} "
                      f"cap/proxy={row['mass_over_proxy']:.4f}")
    print("wrote", os.path.join(OUT, "spherical_autocorrelation_summary.json"))
    print("wrote", csv_path)


if __name__ == "__main__":
    main()
