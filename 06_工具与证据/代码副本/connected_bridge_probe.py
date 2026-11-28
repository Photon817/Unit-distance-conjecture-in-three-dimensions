"""Exact connected counterexample to the single-lattice form of H2'.

Construction
------------
Start with the cubic box B=10 at squared distance N=26.  Its unit-distance
graph has two connected components, each of 500 points.  Translate component 1
by (sqrt2,sqrt3,sqrt5), then add the exact point

    r+ = ( (1+sqrt2)/2,
           sqrt3/2 + v*sqrt10/8,
           sqrt5/2 - v*sqrt6/8 ),      v = sqrt(93-2*sqrt2),

which is at squared distance 26 from p=(0,0,0) and from the translated point
q=(1+sqrt2,sqrt3,sqrt5).  Its mirror r- (flip the v-signs) is also a bridge.
Thus one or two added points make the whole graph connected while preserving all
14472 original edges.

The field is L = Q(sqrt2,sqrt3,sqrt5,v), [L:Q]=16; multiplication uses
v^2 = 93-2*sqrt2.  Every distance and every rank computation below is exact
Fraction arithmetic.  The full difference module has Q-rank 6, so the point set
is contained in NO single rank-3 lattice (rational or irrational): differences
in a 3-generator lattice always have Q-rank at most 3.

This refutes the *exact* connected single-lattice version of H2'.  It does not
refute a piecewise version allowing a bounded number of commensurable clusters
joined by o(n) bridge points.  All U/n^(4/3) values remain far above 1.
"""
from __future__ import annotations

import json
import random
from datetime import datetime
from fractions import Fraction
from pathlib import Path

import commensurability_probe as cp

ROOT = Path(__file__).resolve().parent.parent
F = Fraction
ZERO = F(0)
ONE = F(1)
SIXTEEN = range(16)
ROOT_BIT = {2: 1, 3: 2, 5: 4}
BASIS_LABELS = (
    "1", "sqrt2", "sqrt3", "sqrt6", "sqrt5", "sqrt10", "sqrt15", "sqrt30",
    "v", "v*sqrt2", "v*sqrt3", "v*sqrt6", "v*sqrt5", "v*sqrt10", "v*sqrt15", "v*sqrt30",
)


def kmul(mask1: int, mask2: int) -> tuple[int, Fraction]:
    """Multiply squarefree products of sqrt2, sqrt3, sqrt5."""
    factor = ONE
    mask = 0
    for bit, prime in ((1, 2), (2, 3), (4, 5)):
        a = bool(mask1 & bit)
        b = bool(mask2 & bit)
        if a and b:
            factor *= prime
        elif a ^ b:
            mask |= bit
    return mask, factor


def basis_vector(mask: int, v_power: int = 0) -> tuple[Fraction, ...]:
    return tuple(ONE if i == mask + 8 * v_power else ZERO for i in SIXTEEN)


def mul_basis(i: int, j: int) -> tuple[Fraction, ...]:
    mask1, v1 = i % 8, i // 8
    mask2, v2 = j % 8, j // 8
    mask, factor = kmul(mask1, mask2)
    terms: dict[tuple[int, int], Fraction] = {}
    if v1 and v2:
        terms[(mask, 0)] = terms.get((mask, 0), ZERO) + 93 * factor
        mask_sqrt2, factor_sqrt2 = kmul(mask, 1)
        terms[(mask_sqrt2, 0)] = (
            terms.get((mask_sqrt2, 0), ZERO) - 2 * factor * factor_sqrt2)
    else:
        key = (mask, v1 ^ v2)
        terms[key] = terms.get(key, ZERO) + factor
    out = [ZERO] * 16
    for (mask_result, v_result), coefficient in terms.items():
        out[mask_result + 8 * v_result] += coefficient
    return tuple(out)


MULT_TABLE = [[mul_basis(i, j) for j in range(16)] for i in range(16)]


def fadd(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(x + y for x, y in zip(a, b))


def fsub(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(x - y for x, y in zip(a, b))


def fscale(a: tuple[Fraction, ...], scalar: int | Fraction) -> tuple[Fraction, ...]:
    scalar = F(scalar)
    return tuple(scalar * x for x in a)


def fmul(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    out = [ZERO] * 16
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if not y:
                continue
            product = MULT_TABLE[i][j]
            for k in range(16):
                out[k] += x * y * product[k]
    return tuple(out)


def fconst(n: int | Fraction) -> tuple[Fraction, ...]:
    return tuple(F(n) if i == 0 else ZERO for i in SIXTEEN)


def fnorm2(vector: tuple[tuple[Fraction, ...], ...]) -> tuple[Fraction, ...]:
    out = fconst(0)
    for coordinate in vector:
        out = fadd(out, fmul(coordinate, coordinate))
    return out


def field_selftest() -> dict:
    """Exact field axioms plus the defining relation v^2=93-2sqrt2."""
    v = basis_vector(0, 1)
    expected_v2 = fsub(fconst(93), fscale(basis_vector(1), 2))
    assert fmul(v, v) == expected_v2
    assert fmul(basis_vector(1), basis_vector(1)) == fconst(2)
    assert fmul(basis_vector(2), basis_vector(2)) == fconst(3)
    assert fmul(basis_vector(4), basis_vector(4)) == fconst(5)

    rng = random.Random(20261125)

    def random_element() -> tuple[Fraction, ...]:
        return tuple(F(rng.randint(-3, 3)) for _ in SIXTEEN)

    checked = 0
    for _ in range(120):
        a, b, c = random_element(), random_element(), random_element()
        assert fmul(a, b) == fmul(b, a)
        assert fmul(fmul(a, b), c) == fmul(a, fmul(b, c))
        assert fmul(a, fadd(b, c)) == fadd(fmul(a, b), fmul(a, c))
        checked += 1
    return {
        "status": "PASS",
        "basis": list(BASIS_LABELS),
        "relation": "v^2 = 93 - 2*sqrt2",
        "random_triples_checked": checked,
        "checks": ["commutativity", "associativity", "distributivity", "v^2 relation"],
    }


def embed_point(p: cp.Point, shift: tuple[int, int, int]) -> tuple[tuple[Fraction, ...], ...]:
    coordinates = []
    for value, root in zip(p, shift):
        vector = [ZERO] * 16
        vector[0] = F(value)
        if root:
            vector[ROOT_BIT[root]] += ONE
        coordinates.append(tuple(vector))
    return tuple(coordinates)


def bridge_points() -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    """The two exact intersections of the unit spheres around p and q."""
    v = basis_vector(0, 1)
    half = F(1, 2)
    eighth = F(1, 8)
    common_0 = fscale(fadd(fconst(1), basis_vector(1)), half)
    common_1 = fscale(basis_vector(2), half)
    common_2 = fscale(basis_vector(4), half)
    v_sqrt10 = fscale(fmul(v, basis_vector(1 + 4)), eighth)   # v*sqrt10/8
    v_sqrt6 = fscale(fmul(v, basis_vector(1 + 2)), eighth)    # v*sqrt6/8
    r_plus = (common_0, fadd(common_1, v_sqrt10), fsub(common_2, v_sqrt6))
    r_minus = (common_0, fsub(common_1, v_sqrt10), fadd(common_2, v_sqrt6))
    return r_plus, r_minus


def rank_all_differences(
    embedded: list[tuple[tuple[Fraction, ...], ...]],
    bridges: list[tuple[tuple[Fraction, ...], ...]],
) -> tuple[int, list[list[Fraction]]]:
    root = embedded[0]
    rows = []
    for coordinates in embedded + bridges:
        for coordinate in range(3):
            rows.append(fsub(coordinates[coordinate], root[coordinate]))
    return cp.rank_over_q(rows)


def main() -> None:
    field_test = field_selftest()
    points = cp.points_in_box("cubic", 10)
    norm2 = 26
    graph = cp.graph_data(points, norm2)
    components = sorted(graph["component_sets"], key=lambda component: min(component))
    assert len(components) == 2 and [len(c) for c in components] == [500, 500]
    component_of = {p: i for i, component in enumerate(components) for p in component}

    # No edge crosses the two components before translation.
    for p in points:
        for v in graph["directions"]:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in points:
                assert component_of[p] == component_of[q]

    embedded = [
        embed_point(p, (2, 3, 5) if component_of[p] == 1 else (0, 0, 0))
        for p in points
    ]

    # Translation by t=(sqrt2,sqrt3,sqrt5) creates NO cross-component edge:
    # |d-t|^2=26 would force d.t rational, but d.t=d1*sqrt2+d2*sqrt3+d3*sqrt5
    # is rational only for d=0.  Check every possible difference in the box.
    cross_edges = 0
    for dx in range(-(10 - 1), 10):
        for dy in range(-(10 - 1), 10):
            for dz in range(-(10 - 1), 10):
                if dx == dy == dz == 0:
                    continue
                d_coords = embed_point((dx, dy, dz), (0, 0, 0))
                t_coords = embed_point((0, 0, 0), (2, 3, 5))
                difference = tuple(
                    fsub(d_coords[c], t_coords[c]) for c in range(3))
                if fnorm2(difference) == fconst(norm2):
                    cross_edges += 1
    assert cross_edges == 0

    r_plus, r_minus = bridge_points()
    assert fnorm2(r_plus) == fconst(norm2)
    assert fnorm2(r_minus) == fconst(norm2)
    assert r_plus not in embedded and r_minus not in embedded

    cases = []
    for label, bridges, expected_edges in (
        ("single_bridge", [r_plus], 2),
        ("double_bridge", [r_plus, r_minus], 4),
    ):
        neighbours = []
        for bridge in bridges:
            near = []
            for p, coordinates in zip(points, embedded):
                distance = fnorm2(tuple(
                    fsub(bridge[c], coordinates[c]) for c in range(3)))
                if distance == fconst(norm2):
                    near.append(p)
            assert len(near) == 2, (label, len(near), near)
            assert {component_of[p] for p in near} == {0, 1}
            neighbours.append(near)
        if len(bridges) == 2:
            separation = fnorm2(tuple(
                fsub(r_plus[c], r_minus[c]) for c in range(3)))
            assert separation != fconst(norm2)

        rank, rank_basis = rank_all_differences(embedded, bridges)
        n = len(points) + len(bridges)
        u = graph["edges"] + expected_edges
        cases.append({
            "label": label,
            "n": n,
            "U": u,
            "U_over_n_4_3": u / n ** (4 / 3),
            "original_edges": graph["edges"],
            "added_edges": expected_edges,
            "bridge_count": len(bridges),
            "bridge_endpoints": neighbours,
            "connected": True,
            "connected_after_removing_any_one_added_bridge": len(bridges) == 2,
            "original_components": 2,
            "component_sizes_before_bridge": [500, 500],
            "cross_component_edges_after_translation": cross_edges,
            "edge_direction_rank_over_Q": cp.integer_rank(graph["realised"]),
            "all_point_difference_rank_over_Q": rank,
            "no_single_rank3_lattice": rank > 3,
            "exact_distance_checks": len(points) * len(bridges) + (1 if len(bridges) == 2 else 0),
            "bridge_degree_exact": 2,
            "rank_basis": [[str(x) for x in row] for row in rank_basis],
        })

    payload = {
        "status": "EXACT_COUNTEREXAMPLE",
        "generated_at": datetime.now().astimezone().isoformat(),
        "field": {
            "definition": "L=Q(sqrt2,sqrt3,sqrt5,v), v=sqrt(93-2sqrt2)",
            "degree_over_Q": 16,
            "degree_justification": (
                "minimal polynomial x^4-186x^2+8641 is irreducible; if v were in "
                "K=Q(sqrt2,sqrt3,sqrt5), its conjugate sqrt(93+2sqrt2) would also "
                "be in K, hence sqrt(8641) in K, impossible because the quadratic "
                "subfields of K have squarefree radicands in {2,3,5,6,10,15,30}"),
            "basis": list(BASIS_LABELS),
            "selftest": field_test,
        },
        "base_configuration": {
            "family": "cubic",
            "side": 10,
            "norm2": 26,
            "n": len(points),
            "U": graph["edges"],
            "U_over_n_4_3": graph["edges"] / len(points) ** (4 / 3),
            "components": 2,
            "component_sizes": [500, 500],
            "cross_component_edges_after_translation": cross_edges,
            "cross_edge_proof": "d.t is irrational for every nonzero lattice difference d, because sqrt2,sqrt3,sqrt5 are Q-linearly independent",
        },
        "bridge_formula": {
            "p": "(0,0,0)",
            "q": "(1+sqrt2, sqrt3, sqrt5)",
            "r_plus": "((1+sqrt2)/2, sqrt3/2+v*sqrt10/8, sqrt5/2-v*sqrt6/8)",
            "r_minus": "((1+sqrt2)/2, sqrt3/2-v*sqrt10/8, sqrt5/2+v*sqrt6/8)",
            "v": "sqrt(93-2*sqrt2)",
            "note": "both bridges are at squared distance 26 from p and q; after scaling by 1/sqrt(26) both edges have length 1",
        },
        "cases": cases,
        "conclusions": {
            "literal_connected_single_lattice_H2": "REFUTED exactly: connected, U/n^(4/3)>1.44, full difference rank 6",
            "scope": "no single rank-3 lattice with any real basis contains P, since a 3-generator lattice has difference Q-rank at most 3",
            "corrected_direction": "H2'_piecewise: after deleting o(n) points, P splits into O(1) commensurable clusters; connectors must contribute lower-order edge counts",
            "not_affected": "known upper bounds and the lower-bound constructions are unchanged",
        },
    }
    output = ROOT / "feed副本" / "connected_bridge_probe.json"
    output.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                      encoding="utf-8")

    print(json.dumps({
        "field_selftest": field_test["status"],
        "output": str(output),
        "base": {"n": len(points), "U": graph["edges"], "components": 2},
        "cases": [{
            key: case[key] for key in
            ("label", "n", "U", "U_over_n_4_3", "connected",
             "bridge_count", "all_point_difference_rank_over_Q")
        } for case in cases],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
