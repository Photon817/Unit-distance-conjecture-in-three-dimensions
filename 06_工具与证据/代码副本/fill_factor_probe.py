"""Fill-factor probe: exact factorisation of U/n^(4/3).

Motivation.  A naive reading of the reduction asks to prove that a high-U set is
"cut by o(n) points into lattice-like pieces".  That statement is not provable
from period-iteration: an 8-direction cube core can only be shown to have
n - sum_v (n - r_v) points, and in the tuned regime r_v ~ n/2, so the core is a
vanishing fraction (this script measures it).

What *is* exact is the factorisation

    U / n^(4/3) = f * m / n^(1/3),      f = U / (n * m) in [0,1],

where m is the number of *undirected* realised unit directions and f is the
"fill factor": the fraction of available (point, direction) incidences that are
actually realised.  m is arithmetic (m = r3(N)/2 for lattice sets), f is
geometric.  All difficulty of the upper bound sits in f; the structure question
(lattice or not) is only one possible route to bounding f.

Everything here is integer arithmetic; no floating point enters the counts.
"""
from __future__ import annotations

import json
from pathlib import Path

import commensurability_probe as cp

OUT = Path(__file__).resolve().parents[1] / "feed副本" / "fill_factor_probe.json"


def cube_core(points: set[cp.Point], s: int) -> tuple[int, list[int]]:
    """Points whose full +-s cube of neighbours is present, plus defects."""
    cube = [(dx, dy, dz) for dx in (-s, s) for dy in (-s, s) for dz in (-s, s)]
    core = 0
    for (x, y, z) in points:
        if all((x + dx, y + dy, z + dz) in points for dx, dy, dz in cube):
            core += 1
    defects = [
        len(points) - len({p for p in points if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) in points})
        for v in cube if v != (0, 0, 0)
    ]
    return core, defects


def main() -> None:
    cases = []
    for family, side, s in [
        ("cubic", 12, 4), ("cubic", 16, 6), ("cubic", 20, 8), ("cubic", 20, 9),
        ("cubic", 24, 10), ("cubic", 28, 12), ("cubic", 32, 14), ("cubic", 40, 18),
    ]:
        points = cp.points_in_box(family, side)
        n = len(points)
        graph = cp.graph_data(points, s * s)
        u = graph["edges"]
        m = len(graph["realised"]) // 2          # undirected realised directions
        available = len(cp.difference_vectors(s * s)) // 2
        f = u / (n * m) if m else 0.0
        core, defects = cube_core(points, s)
        cases.append({
            "family": family, "box_side": side, "distance": s,
            "n": n, "U": u,
            "m_realised_undirected": m,
            "m_available_undirected": available,
            "fill_factor": f,
            "U_over_n_4_3": u / n ** (4 / 3),
            "factorised_value": f * m / n ** (1 / 3),
            "cube_core_points": core,
            "cube_core_fraction": core / n,
            "predicted_core_fraction": max(0.0, (side - 2 * s) / side) ** 3,
            "defect_sum": sum(defects),
            "non_core_by_union_bound": sum(defects),
            "non_core_actual": n - core,
            "union_bound_valid": n - core <= sum(defects),
            "bound_slack": sum(defects) - (n - core),
        })

    payload = {
        "status": "EXACT_INTEGER_MEASUREMENT",
        "purpose": (
            "locate the whole difficulty of the upper bound in the fill factor f, "
            "and show that 'large lattice-like core' cannot be obtained by period "
            "iteration because the core is a vanishing fraction"
        ),
        "identity": "U/n^(4/3) = f * m / n^(1/3),  f = U/(n*m)",
        "trivial_bound_used": "f <= 1 gives U/n^(4/3) <= m/n^(1/3) = r3(N)/(2 n^(1/3)), which is ~pi at the tuned optimum (about 2x too weak)",
        "cases": cases,
    }
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2))
    print("%7s %3s %3s %7s %9s %5s %8s %9s %9s %9s" % (
        "family", "B", "s", "n", "U", "m", "f", "U/n^4/3", "f*m/n^1/3", "core_frac"))
    for c in cases:
        print("%7s %3d %3d %7d %9d %5d %8.4f %9.4f %9.4f %9.5f" % (
            c["family"], c["box_side"], c["distance"], c["n"], c["U"],
            c["m_realised_undirected"], c["fill_factor"], c["U_over_n_4_3"],
            c["factorised_value"], c["cube_core_fraction"]))
    assert all(c["union_bound_valid"] for c in cases), "union bound broken"
    print("union bound |P\\Q| <= sum_v (n - r_v) holds in all", len(cases), "cases")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
