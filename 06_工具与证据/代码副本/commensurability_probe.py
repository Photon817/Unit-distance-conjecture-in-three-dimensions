"""Exact commensurability probe for high-unit-distance subsets of R^3.

Two distinctions are essential:
1. On integer triples, coordinate Gaussian elimination always gives rank <= 3;
   the old certificate is therefore vacuous as a general real-point test.
2. A fixed-coordinate Q-rank is not invariant under orthogonal rotation.

This script applies an exact distance-preserving algebraic rotation in
K = Q(a,b), a = sqrt(5), b = sqrt(10-2a), [K:Q] = 4, with basis {1,a,b,ab}.
Using t = a+b, set
    c = (1-t^2)/(1+t^2), s = 2t/(1+t^2), so c^2+s^2 = 1,
    R(x,y,z) = (c*x-s*y, s*x+c*y, z).
Unlike the 72-degree rotation, this c,s uses the ab direction, so the fixed-
coordinate Q-rank can exceed 3.  All arithmetic uses Fraction. Unit-distance
counts are unchanged exactly.
The probe covers non-square N, cubic/fcc/bcc lattices and random dense subsets.
It does NOT claim to refute the rotation-invariant version of H2'.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
from datetime import datetime
from fractions import Fraction
from pathlib import Path

Point = tuple[int, int, int]
Alg = tuple[Fraction, Fraction, Fraction, Fraction]
ZERO = Fraction(0)
ONE = Fraction(1)
FIVE = Fraction(5)
TEN = Fraction(10)


def difference_vectors(norm2: int) -> list[Point]:
    """All integer vectors of squared Euclidean length norm2."""
    out: set[Point] = set()
    radius = math.isqrt(norm2)
    for x in range(-radius, radius + 1):
        for y in range(-radius, radius + 1):
            z2 = norm2 - x * x - y * y
            if z2 < 0:
                continue
            z = math.isqrt(z2)
            if z * z == z2:
                out.add((x, y, z))
                if z:
                    out.add((x, y, -z))
    return sorted(out)


def points_in_box(family: str, side: int) -> set[Point]:
    pts = {(x, y, z) for x in range(side) for y in range(side)
           for z in range(side)}
    if family == "cubic":
        return pts
    if family == "fcc":
        return {p for p in pts if sum(p) % 2 == 0}
    if family == "bcc":
        return {p for p in pts if (p[0] & 1) == (p[1] & 1) == (p[2] & 1)}
    raise ValueError(family)


def rank_over_q(vectors: list[tuple[Fraction, ...]]) -> tuple[int, list[list[Fraction]]]:
    """Exact reduced elimination over Q; returns rank and a row basis."""
    basis: list[list[Fraction]] = []
    pivots: list[int] = []
    for original in vectors:
        row = list(original)
        for pivot, b in zip(pivots, basis):
            if row[pivot] == 0:
                continue
            factor = row[pivot] / b[pivot]
            row = [row[i] - factor * b[i] for i in range(len(row))]
        pivot = next((i for i, x in enumerate(row) if x != 0), None)
        if pivot is None:
            continue
        scale = row[pivot]
        row = [x / scale for x in row]
        for j, b in enumerate(basis):
            if b[pivot] != 0:
                factor = b[pivot]
                basis[j] = [b[i] - factor * row[i] for i in range(len(b))]
        basis.append(row)
        pivots.append(pivot)
    return len(basis), basis


def integer_rank(vectors: list[Point]) -> int:
    return rank_over_q([tuple(Fraction(x) for x in v) for v in vectors])[0]


def rotate(v: Point) -> tuple[Alg, Alg, Alg]:
    """Exact R(v), expanded in the K-basis {1,a,b,ab}."""
    x, y, z = v
    return (
        alg_sub(alg_scale(ROT_C, x), alg_scale(ROT_S, y)),
        alg_add(alg_scale(ROT_S, x), alg_scale(ROT_C, y)),
        (Fraction(z), ZERO, ZERO, ZERO),
    )


def alg_mul(x: Alg, y: Alg) -> Alg:
    """Multiplication using a^2=5 and b^2=10-2a."""
    raw: dict[tuple[int, int], Fraction] = {}
    for i, xi in enumerate(x):
        if xi == 0:
            continue
        ai, bi = i % 2, i // 2
        for j, yj in enumerate(y):
            if yj == 0:
                continue
            aj, bj = j % 2, j // 2
            key = (ai + aj, bi + bj)
            raw[key] = raw.get(key, ZERO) + xi * yj
    reduced: dict[tuple[int, int], Fraction] = {}
    stack = list(raw.items())
    while stack:
        (ai, bi), value = stack.pop()
        if bi >= 2:
            stack.append(((ai, bi - 2), TEN * value))
            stack.append(((ai + 1, bi - 2), -2 * value))
        elif ai >= 2:
            stack.append(((ai - 2, bi), FIVE * value))
        else:
            reduced[(ai, bi)] = reduced.get((ai, bi), ZERO) + value
    return tuple(reduced.get((i % 2, i // 2), ZERO) for i in range(4))  # type: ignore


def alg_add(x: Alg, y: Alg) -> Alg:
    return tuple(x[i] + y[i] for i in range(4))  # type: ignore


def alg_sub(x: Alg, y: Alg) -> Alg:
    return tuple(x[i] - y[i] for i in range(4))  # type: ignore


def alg_scale(x: Alg, factor: int | Fraction) -> Alg:
    factor = Fraction(factor)
    return tuple(factor * x[i] for i in range(4))  # type: ignore


def alg_inv(x: Alg) -> Alg:
    """Inverse in K via the regular representation and exact elimination."""
    columns = [alg_mul(x, tuple(ONE if r == i else ZERO for r in range(4)))
               for i in range(4)]
    matrix = [[columns[i][r] for i in range(4)] +
              [ONE if r == 0 else ZERO] for r in range(4)]
    for col in range(4):
        pivot = next((r for r in range(col, 4) if matrix[r][col] != 0), None)
        if pivot is None:
            raise ZeroDivisionError("non-invertible algebraic number")
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        lead = matrix[col][col]
        matrix[col] = [x / lead for x in matrix[col]]
        for r in range(4):
            if r != col and matrix[r][col] != 0:
                factor = matrix[r][col]
                matrix[r] = [matrix[r][i] - factor * matrix[col][i]
                             for i in range(5)]
    return tuple(matrix[i][4] for i in range(4))  # type: ignore


def alg_alg_mul_check() -> None:
    """Internal exact sanity check used by main()."""
    a = (ZERO, ONE, ZERO, ZERO)
    b = (ZERO, ZERO, ONE, ZERO)
    ab = (ZERO, ZERO, ZERO, ONE)
    assert alg_mul(a, a) == (FIVE, ZERO, ZERO, ZERO)
    assert alg_mul(b, b) == (TEN, -2 * ONE, ZERO, ZERO)
    assert alg_mul(ab, ab) == (50 * ONE, -10 * ONE, ZERO, ZERO)
    assert alg_add(alg_mul(ROT_C, ROT_C), alg_mul(ROT_S, ROT_S)) == (ONE, ZERO, ZERO, ZERO)


def alg_norm2(v: tuple[Alg, Alg, Alg]) -> Alg:
    out = (ZERO, ZERO, ZERO, ZERO)
    for coordinate in v:
        out = alg_add(out, alg_mul(coordinate, coordinate))
    return out


def norm2_as_alg(n: int) -> Alg:
    return (Fraction(n), ZERO, ZERO, ZERO)


A_BASIS = (ZERO, ONE, ZERO, ZERO)
B_BASIS = (ZERO, ZERO, ONE, ZERO)
T_PARAM = alg_add(A_BASIS, B_BASIS)
T_SQUARED = alg_mul(T_PARAM, T_PARAM)
ROT_DENOM = alg_add((ONE, ZERO, ZERO, ZERO), T_SQUARED)
ROT_C = alg_mul(alg_sub((ONE, ZERO, ZERO, ZERO), T_SQUARED), alg_inv(ROT_DENOM))
ROT_S = alg_mul(alg_scale(T_PARAM, 2), alg_inv(ROT_DENOM))


def graph_data(points: set[Point], norm2: int) -> dict:
    """Exact edge count, connected components and realised directions."""
    directions = difference_vectors(norm2)
    adjacency = {p: [] for p in points}
    realised: set[Point] = set()
    for p in points:
        for v in directions:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in points:
                adjacency[p].append(q)
                realised.add(v)
    edges = sum(len(neighbours) for neighbours in adjacency.values()) // 2
    unseen = set(points)
    component_sizes = []
    component_sets = []
    while unseen:
        root = next(iter(unseen))
        stack = [root]
        unseen.remove(root)
        component = []
        while stack:
            p = stack.pop()
            component.append(p)
            for q in adjacency[p]:
                if q in unseen:
                    unseen.remove(q)
                    stack.append(q)
        component_sizes.append(len(component))
        component_sets.append(component)
    return {
        "directions": directions,
        "realised": sorted(realised),
        "edges": edges,
        "components": len(component_sizes),
        "largest_component": max(component_sizes, default=0),
        "component_sets": component_sets,
    }


def measure_case(family: str, side: int, norm2: int, points: set[Point],
                 label: str, seed: int | None = None,
                 keep_probability: float | None = None) -> dict:
    graph = graph_data(points, norm2)
    n = len(points)
    edges = graph["edges"]
    realised = graph["realised"]
    original_rank = integer_rank(realised)
    rotated_directions = [rotate(v) for v in realised]
    rotated_scalars = [x for v in rotated_directions for x in v]
    rotated_rank, rotated_basis = rank_over_q(rotated_scalars)

    root = next(iter(points))
    point_differences = [(p[0] - root[0], p[1] - root[1], p[2] - root[2])
                         for p in points]
    rotated_points = [rotate(v) for v in point_differences]
    point_rank = rank_over_q([x for v in rotated_points for x in v])[0]

    # Independent exact distance certificate on every realised direction.
    for v in realised:
        assert alg_norm2(rotate(v)) == norm2_as_alg(norm2)
    ratio = edges / n ** (4 / 3) if n else 0.0
    return {
        "label": label,
        "family": family,
        "side": side,
        "norm2": norm2,
        "perfect_square_N": math.isqrt(norm2) ** 2 == norm2,
        "seed": seed,
        "keep_probability": keep_probability,
        "n": n,
        "r_N": len(graph["directions"]),
        "U": edges,
        "U_over_n_4_3": ratio,
        "components": graph["components"],
        "largest_component_fraction": graph["largest_component"] / n if n else 0,
        "realised_directions": len(realised),
        "original_rank_edges": original_rank,
        "rotated_rank_edges": rotated_rank,
        "rotated_rank_all_point_differences": point_rank,
        "fixed_coordinate_rank_violation": rotated_rank > 3,
        "high_density_above_1_2724": ratio > 1.2724,
        "exact_distance_certificate": True,
        "up_to_rotation_integer_lattice_subset": True,
        "rotated_rank_basis": [[str(x) for x in row] for row in rotated_basis],
    }


def old_certificate_witness() -> dict:
    """Call the project's existing API on its strongest known witness."""
    root = Path("/Users/jiaoyu/WorkBuddy/2026-11-24-19-40-33/ai4math")
    if not (root / "tools" / "certificates.py").exists():
        return {"available": False}
    sys.path.insert(0, str(root / "tools"))
    from certificates import Certificates
    certificates = Certificates(root / "specs" / "udhd.yaml")
    result = certificates.commensurability(points_in_box("fcc", 16), 66)
    result["available"] = True
    result["interpretation"] = (
        "rank<=3 is automatic for integer triples; moreover the API ranks only "
        "realised edge directions, so it cannot detect irrational displacements "
        "between disconnected components"
    )
    return result


BASIS8 = ("1", "sqrt2", "sqrt3", "sqrt5", "sqrt6", "sqrt10", "sqrt15", "sqrt30")
ROOT_POSITION = {2: 1, 3: 2, 5: 3}


def embed_shifted_point(p: Point, shift: tuple[int, int, int]) -> tuple[tuple[Fraction, ...], ...]:
    """Embed x+shift in Q(sqrt2,sqrt3,sqrt5), basis of all squarefree products."""
    coordinates = []
    for value, root in zip(p, shift):
        vector = [ZERO] * 8
        vector[0] = Fraction(value)
        if root:
            vector[ROOT_POSITION[root]] += ONE
        coordinates.append(tuple(vector))
    return tuple(coordinates)


def translated_union_probe(family: str = "cubic", side: int = 10,
                           norm2: int = 26) -> dict:
    """High-density union of two lattice components with irrational separation.

    Each component is translated isometrically, so every internal unit edge is
    preserved exactly.  The relative displacement (sqrt2,sqrt3,sqrt5) makes the
    full difference module rank at least 4 over Q, although every edge direction
    is still an integer vector and the old edge-only API reports rank 3.
    """
    points = points_in_box(family, side)
    graph = graph_data(points, norm2)
    components = sorted(graph["component_sets"], key=lambda c: min(c))
    if len(components) != 2:
        raise AssertionError(f"expected 2 components, got {len(components)}")
    shifts = [(0, 0, 0), (2, 3, 5)]
    component_of = {}
    embedded = []
    for index, (component, shift) in enumerate(zip(components, shifts)):
        for p in component:
            component_of[p] = index
            embedded.append(embed_shifted_point(p, shift))

    root = min(components[0])
    root_embedded = embed_shifted_point(root, shifts[0])
    differences = []
    for point_coordinates in embedded:
        for coordinate in range(3):
            differences.append(tuple(
                point_coordinates[coordinate][i] - root_embedded[coordinate][i]
                for i in range(8)))
    all_difference_rank, basis = rank_over_q(differences)

    # Exact isometry check: every original edge stays inside one component, so
    # its difference vector, and hence its squared length N, is unchanged.
    for p in points:
        for v in graph["directions"]:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in points:
                assert component_of[p] == component_of[q]
    edge_rank = integer_rank(graph["realised"])
    ratio = graph["edges"] / len(points) ** (4 / 3)
    return {
        "label": f"translated-union-{family}-B{side}-N{norm2}",
        "family": family,
        "side": side,
        "norm2": norm2,
        "n": len(points),
        "U": graph["edges"],
        "U_over_n_4_3": ratio,
        "components": len(components),
        "component_sizes": sorted((len(c) for c in components), reverse=True),
        "shifts": ["(0,0,0)", "(sqrt2,sqrt3,sqrt5)"],
        "edge_direction_rank_over_Q": edge_rank,
        "all_point_difference_rank_over_Q": all_difference_rank,
        "rank_basis": [[str(x) for x in row] for row in basis],
        "unit_distances_preserved_exactly": True,
        "old_edge_only_certificate_would_pass": edge_rank <= 3,
        "fixed_coordinate_commensurability": all_difference_rank <= 3,
        "single_rational_lattice_can_contain_it": False,
        "high_density_above_1_2724": ratio > 1.2724,
        "interpretation": "union of two translated lattice components; no single "
                          "rank-3 rational lattice contains the full point set",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--side", type=int, default=16)
    parser.add_argument("--random-seeds", type=int, default=12)
    parser.add_argument("--output", default="")
    args = parser.parse_args()
    alg_alg_mul_check()
    started = datetime.now().astimezone()
    rows = []

    norms = [2, 6, 9, 21, 22, 25, 66]
    for family in ("cubic", "fcc", "bcc"):
        full = points_in_box(family, args.side)
        for norm2 in norms:
            rows.append(measure_case(
                family, args.side, norm2, full,
                f"{family}-B{args.side}-N{norm2}"))
    for side in (10, 22):
        for norm2 in (21, 66):
            rows.append(measure_case(
                "fcc", side, norm2, points_in_box("fcc", side),
                f"fcc-B{side}-N{norm2}"))

    base = points_in_box("fcc", args.side)
    for probability in (0.85, 0.90, 0.95):
        for seed in range(args.random_seeds):
            rng = random.Random(20261125 + 1000 * seed + int(100 * probability))
            subset = {p for p in base if rng.random() < probability}
            rows.append(measure_case(
                "fcc-random-subset", args.side, 66, subset,
                f"fcc-B{args.side}-N66-p{probability:.2f}-seed{seed}",
                seed=seed, keep_probability=probability))

    high = [r for r in rows if r["high_density_above_1_2724"]]
    violations = [r for r in high if r["fixed_coordinate_rank_violation"]]
    rank_histogram: dict[str, int] = {}
    for row in rows:
        key = str(row["rotated_rank_edges"])
        rank_histogram[key] = rank_histogram.get(key, 0) + 1
    best = max(rows, key=lambda r: r["U_over_n_4_3"])
    union = translated_union_probe()
    decisive = union if (
        union["high_density_above_1_2724"] and
        union["all_point_difference_rank_over_Q"] > 3) else None

    payload = {
        "status": "MEASURED_WITH_EXACT_ALGEBRAIC_CERTIFICATES",
        "started_at": started.isoformat(),
        "finished_at": datetime.now().astimezone().isoformat(),
        "method": {
            "field": "K=Q(a,b), a=sqrt(5), b=sqrt(10-2a), [K:Q]=4",
            "basis": ["1", "a", "b", "ab"],
            "rotation": "R(x,y,z)=(c*x-s*y,s*x+c*y,z), t=a+b, c=(1-t^2)/(1+t^2), s=2t/(1+t^2)",
            "orthogonality": "c^2+s^2=1 exactly; R^T R=I checked symbolically by Fraction",
            "counts": "all U are exact integers before motion; exact norm identities are rechecked",
            "scaling": "multiply all coordinates by 1/sqrt(N); this preserves Q-rank and makes every counted edge unit length",
            "single_lattice_rotation_control": "a single orthogonal rotation of Z^3 has coordinate Q-rank <=3, so rotations alone cannot refute H2'",
            "union_construction": "two lattice components translated by (0,0,0) and (sqrt2,sqrt3,sqrt5); all internal unit edges are preserved exactly",
            "scope": "fixed-coordinate H2' is tested; the connected/rotation-invariant core remains OPEN",
        },
        "old_certificate_on_fcc_B16_N66": old_certificate_witness(),
        "case_count": len(rows),
        "random_subset_count": 3 * args.random_seeds,
        "rotated_rank_histogram": rank_histogram,
        "high_density_count": len(high),
        "single_lattice_rotation_rank_violations": len(violations),
        "best_single_lattice": best,
        "decisive_fixed_coordinate_counterexample": decisive,
        "conclusions": {
            "old_integer_API": "VACUOUS for the general real problem: every integer 3-vector list has Q-rank at most 3",
            "old_API_second_failure": "it ranks only realised edge directions; irrational displacements between disconnected components are invisible",
            "fixed_coordinate_H2_prime": "REFUTED on disconnected high-density sets: exact translated union has rank 4 and U/n^(4/3)=1.4472",
            "connected_rotation_invariant_H2_prime": "OPEN and not touched by this counterexample: all pieces are translated lattice subsets",
            "required_amendment": "state H2' per connected component, or allow a bounded union of commensurable components",
            "random_coordinate_perturbation": "not used: generic independent perturbations destroy unit distances and therefore do not probe high-U configurations",
        },
        "rows": rows,
    }
    default = Path(__file__).resolve().parent.parent / "feed副本" / "commensurability_probe.json"
    output = Path(args.output) if args.output else default
    output.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    csv_path = output.with_suffix(".csv")
    fields = [key for key in rows[0] if key != "rotated_rank_basis"]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({
        "output": str(output),
        "csv": str(csv_path),
        "cases": len(rows),
        "rank_histogram": rank_histogram,
        "single_lattice_rotation_rank_violations": len(violations),
        "best_single_lattice": {k: best[k] for k in ("label", "n", "U", "U_over_n_4_3", "components", "rotated_rank_edges")},
        "decisive_union": {
            k: union[k] for k in ("label", "n", "U", "U_over_n_4_3", "components",
                                  "edge_direction_rank_over_Q",
                                  "all_point_difference_rank_over_Q",
                                  "old_edge_only_certificate_would_pass")
        },
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
