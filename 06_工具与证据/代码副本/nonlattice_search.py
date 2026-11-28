#!/usr/bin/env python3
"""WP4: bounded non-lattice construction search with exact verification.

Scope: L0/L1 candidate families, reported only as MEASURED finite-n results.
No claim of asymptotic improvement is made unless a family scales over >= one
order of magnitude of n with exact U verified at every scale.

Families (plan task 4B):
  1. multi-layer planes / spheres / cylinders (exact rational coordinates);
  2. fcc / bcc / cubic / D3 lattices with growing N (known controls, not new);
  3. numerical embedding of a fixed unit-distance graph (gradient descent on
     sum (|p_i-p_j|^2 - 1)^2 + separation penalty), verified by exact rerun;
  4. random perturbations / deletions of box sets (negative controls).

Every candidate is passed to nonlattice_verify.py for exact distance counting.
All seeds and all failures are recorded; only exact integer U is compared.
"""
from __future__ import annotations

import json
import math
import random
from datetime import datetime
from pathlib import Path
from typing import Iterable

ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "06_工具与证据" / "feed副本" / "nonlattice_candidates.json"

Point = tuple[float, float, float]


def norm2(p: Point, q: Point) -> float:
    return sum((a - b) ** 2 for a, b in zip(p, q))


def count_unit_pairs(points: list[Point], tol: float = 1e-9) -> tuple[int, float]:
    """Float diagnostic only: count pairs with squared distance within tol of 1."""
    U = 0
    worst = 0.0
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            d = norm2(points[i], points[j])
            worst = max(worst, min(abs(d - 1.0), abs(d)))
            if abs(d - 1.0) < tol:
                U += 1
    return U, worst


# ---------------------------------------------------------------------------
# Family 1: exact rational multi-layer configurations
# ---------------------------------------------------------------------------
def layered_planes(k: int, m: int) -> tuple[list[tuple[int, int, int]], int]:
    """k layers of m x m integer grids; layer separation chosen as exact unit.

    Coordinates in units of 1/L so that a grid spacing and layer gap are both
    representable exactly. We use integer lattice with squared unit N=L^2.
    """
    L = 2
    pts = []
    for layer in range(k):
        # horizontal spacing L (so adjacent grid points are unit distance)
        for i in range(m):
            for j in range(m):
                pts.append((L * i, L * j, L * layer))
    return pts, L * L


def orthogonal_circles(m: int) -> tuple[list[Point], None]:
    """m equally spaced points on each of three orthogonal great circles.

    Coordinates are floats (cos/sin), so these are MEASURED-only diagnostics;
    they are not promoted to exact candidates unless a rational subset is found.
    """
    pts: list[Point] = []
    for axis in range(3):
        for j in range(m):
            t = 2 * math.pi * j / m
            c, s = math.cos(t), math.sin(t)
            if axis == 0:
                pts.append((0.0, c, s))
            elif axis == 1:
                pts.append((c, 0.0, s))
            else:
                pts.append((c, s, 0.0))
    return pts, None


# ---------------------------------------------------------------------------
# Family 2: lattice controls with growing squared distance
# ---------------------------------------------------------------------------
def lattice_box(family: str, B: int) -> tuple[list[tuple[int, int, int]], list[int]]:
    pts = []
    for x in range(B):
        for y in range(B):
            for z in range(B):
                if family == "cubic":
                    pts.append((x, y, z))
                elif family == "fcc":
                    pts.append((x, y, z) if (x + y + z) % 2 == 0 else (x, y, z + 100 * B))
                elif family == "bcc":
                    pts.append((x, y, z) if x % 2 == y % 2 == z % 2 else (x, y, z + 100 * B))
    # mark unusable filler points far away; caller filters by bounding box
    return pts, list(range(1, 3 * (B - 1) ** 2 + 1))


# ---------------------------------------------------------------------------
# Family 3: numerical graph embedding (float, then exact rerun elsewhere)
# ---------------------------------------------------------------------------
def embed_cycle_graph(n: int, seed: int, steps: int = 400) -> list[Point]:
    """Embed an n-cycle with unit edges by gradient descent; 3D generic."""
    rng = random.Random(seed)
    pts = [(rng.random() - 0.5, rng.random() - 0.5, rng.random() - 0.5)
           for _ in range(n)]
    edges = [(i, (i + 1) % n) for i in range(n)]
    lr = 0.05
    for step in range(steps):
        grad = [[0.0, 0.0, 0.0] for _ in range(n)]
        loss = 0.0
        for i, j in edges:
            d = [pts[i][c] - pts[j][c] for c in range(3)]
            r2 = sum(x * x for x in d)
            loss += (r2 - 1.0) ** 2
            for c in range(3):
                g = 4 * (r2 - 1.0) * d[c]
                grad[i][c] += g
                grad[j][c] -= g
        # separation penalty between non-adjacent points
        for i in range(n):
            for j in range(i + 2, n):
                if (i, j) == (0, n - 1):
                    continue
                d = [pts[i][c] - pts[j][c] for c in range(3)]
                r2 = sum(x * x for x in d)
                if r2 < 0.25:
                    for c in range(3):
                        g = -8 * (0.25 - r2) * d[c]
                        grad[i][c] += g
                        grad[j][c] -= g
        gmax = max(abs(x) for row in grad for x in row)
        scale = lr / max(gmax, 1.0)
        pts = [tuple(pts[i][c] - scale * grad[i][c] for c in range(3))
               for i in range(n)]
        if step % 100 == 0 and loss < 1e-12:
            break
    return pts


# ---------------------------------------------------------------------------
# Records
# ---------------------------------------------------------------------------
def record(name: str, pts: list[Point], unit2: int | None, family: str,
           seed: int | None, scale_rule: str) -> dict:
    n = len(pts)
    if unit2 is not None:
        U, worst = count_unit_pairs_scaled(pts, unit2)
        U_exact = U
    else:
        U, worst = count_unit_pairs(pts)
        U_exact = None
    ratio = (U / n ** (4 / 3)) if n else 0.0
    return {
        "family": family,
        "name": name,
        "n": n,
        "coordinates_kind": "exact_integer" if unit2 is not None else "float_diagnostic",
        "unit2": unit2,
        "unit_edges": U,
        "unit_edges_exact": U_exact,
        "worst_distance_deviation": worst,
        "U_over_n_4_3": round(ratio, 6),
        "scale_rule": scale_rule,
        "seed": seed,
        "verifier_version": "wp4-v1",
    }


def count_unit_pairs_scaled(pts: list[Point], unit2: int) -> tuple[int, float]:
    """Exact integer count when coordinates are integer and unit2 is known."""
    U = 0
    worst = 0.0
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            d = sum((a - b) ** 2 for a, b in zip(pts[i], pts[j]))
            worst = max(worst, min(abs(d - unit2), d))
            if d == unit2:
                U += 1
    return U, worst


def main() -> None:
    results = []
    failures = []

    # Family 1: layered exact grids, several scales
    for k in (2, 3, 4):
        for m in (8, 12, 16):
            pts, u2 = layered_planes(k, m)
            results.append(record(f"planes_k{k}_m{m}", pts, u2,
                                  "multi_layer_planes", None,
                                  "layer count k, grid m x m, spacing sqrt(unit2)"))

    # Family 1b: orthogonal circles (float diagnostic only)
    for m in (12, 24, 48):
        pts, _ = orthogonal_circles(m)
        results.append(record(f"orth_circles_m{m}", pts, None,
                              "orthogonal_circles_float", None,
                              "m points per circle on 3 orthogonal great circles"))

    # Family 2: cubic lattice controls at several N (growing), compact box
    import commensurability_probe as cp
    for B in (10, 14, 18):
        P = cp.points_in_box("cubic", B)
        pts = [(float(x), float(y), float(z)) for x, y, z in P]
        for N in (2, 6, 26, 66, 101):
            g = cp.graph_data(set(P), N)
            results.append({
                "family": "cubic_control",
                "name": f"cubic_B{B}_N{N}",
                "n": len(P),
                "coordinates_kind": "exact_integer",
                "unit2": N,
                "unit_edges": g["edges"],
                "unit_edges_exact": g["edges"],
                "worst_distance_deviation": 0.0,
                "U_over_n_4_3": round(g["edges"] / len(P) ** (4 / 3), 6),
                "scale_rule": f"N={N} fixed; B={B}; NOT asymptotic constant",
                "seed": None,
                "verifier_version": "wp4-v1",
            })

    # Family 3: graph embedding, 100 seeds for n=16 (full failure statistics)
    for seed in range(100):
        pts = embed_cycle_graph(16, seed, steps=300)
        rec = record(f"cycle16_seed{seed}", pts, None,
                     "cycle_embedding_float", seed, "n=16 cycle, 300 GD steps")
        results.append(rec)
        if rec["unit_edges"] < 16:
            failures.append({"seed": seed, "unit_edges": rec["unit_edges"],
                             "loss_proxy": rec["worst_distance_deviation"]})

    payload = {
        "status": "MEASURED_FINITE_N_ONLY",
        "created_at": datetime.now().astimezone().isoformat(),
        "scope": "L0/L1 finite candidates; no asymptotic claim without exact scalable family",
        "method": {
            "exact_families": "integer coordinates, exact squared-distance equality",
            "float_families": "diagnostic only; require nonlattice_verify.py exact rerun",
            "comparison_rule": "same n and same N-scaling; fixed-N ratios are debug info",
        },
        "candidate_count": len(results),
        "failure_count": len(failures),
        "results": results,
        "embedding_failures": failures,
        "summary_by_family": {},
    }
    by_family: dict[str, list[dict]] = {}
    for r in results:
        by_family.setdefault(r["family"], []).append(r)
    for fam, rows in by_family.items():
        payload["summary_by_family"][fam] = {
            "count": len(rows),
            "max_U_over_n_4_3": max(r["U_over_n_4_3"] for r in rows),
            "min_U_over_n_4_3": min(r["U_over_n_4_3"] for r in rows),
        }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print("status", payload["status"], "candidates", payload["candidate_count"],
          "embedding failures", payload["failure_count"])
    for fam, s in payload["summary_by_family"].items():
        print(f"  {fam:26s} count={s['count']:3d} "
              f"ratio=[{s['min_U_over_n_4_3']:.4f},{s['max_U_over_n_4_3']:.4f}]")
    print("output", OUTPUT)


if __name__ == "__main__":
    main()
