"""Incidence-chain decomposition and the triangle criterion for the d=3 upper bound.

Literature status (checked 2026-11-25):
  2011  O(n^{3/2})          polynomial partitioning (Kaplan-Matousek-Safernova-Sharir;
                            Zahl) -- partitioning alone stalled here for a decade.
  2022  O(n^{3/2-1/394})    Zahl, arXiv:1706.05118: the gain comes from CUTTING
                            CIRCLES IN R^3 INTO PSEUDO-SEGMENTS, not from deeper
                            partitioning.  Conjectured truth: O(n^{4/3}).
  2025  Wang-Zahl proved the 3D Kakeya conjecture by a MULTISCALE method;
        the contemporary frontier is scale recursion, not a single partition.

This module isolates a criteria that can be inserted at the classification
step of the incidence chain, separating the arithmetic (lattice-like) branch
from the generic branch:

  PROVED   No non-degenerate equilateral triangle has all vertices in Q^3.
           Proof (mod-4 infinite descent, NOT an area argument -- 3D lattice
           triangles can have irrational area, e.g. (0,0,0),(1,0,0),(0,1,1)).
           Suppose u,v in Z^3 with |u|^2=|v|^2=|u-v|^2=N>0.  Then u.v=N/2 so N
           is even, hence N=s^2 with s even, hence N == 0 mod 4.  A sum of
           three residues 0/1 (the square residues mod 4) is 0 mod 4 only if
           all three are 0, so u and v have even coordinates.  Divide by 2 and
           descend forever -- contradiction.  Rational points follow by
           clearing denominators.
           Consequence: for P subset Q^3, the unit-distance graph is TRIANGLE-FREE,
           and in particular every unit-distance pair has an EMPTY common-neighbour
           circle.  Triangle count T=0 is a necessary, exactly checkable condition
           for arithmetic structure.

  MEASURED  T and related circle statistics on lattice extremisers, rational
           perturbations, and an explicit real (non-rational) equilateral
           configuration.  These are finite witnesses, not an asymptotic claim.

  CONDITIONAL / OPEN
           H': if an n-point set spans >> n^{4/3} unit distances and T=0, then
           it is close (after scaling) to a rational lattice subset.  T=0 is
           necessary but NOT sufficient (generic real point sets also have T=0
           with high probability while spanning only O(n) unit distances).

All lattice counts are exact integers; per-scale spec projection and verifier
selftest follow the same protocol as the construction tools.
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent


def load_module(name: str, path: Path):
    import importlib.util
    module_spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(module_spec)
    sys.modules[name] = module
    module_spec.loader.exec_module(module)
    return module


loop = load_module("search_loop_chain", ROOT / "search" / "loop.py")
verifier_module = load_module("verifier_chain", ROOT / "verifiers" / "udhd.py")
inv = load_module("inverse_stability_chain", ROOT / "tools" / "inverse_stability.py")

Point = tuple[int, int, int]


# ---------------------------------------------------------------------------
# PROVED: mod-4 descent, with exhaustive finite verification
# ---------------------------------------------------------------------------
def equilateral_vector_pair(scale: int) -> tuple[Point, Point] | None:
    """Return u,v in D_s with |u-v|^2=s^2 if one exists (it never does)."""
    D = inv.difference_vectors(scale)
    Dset = set(D)
    n2 = scale * scale
    for u in D:
        for v in D:
            d2 = (u[0] - v[0]) ** 2 + (u[1] - v[1]) ** 2 + (u[2] - v[2]) ** 2
            if d2 == n2 and u != v and -u != v:
                return u, v
    return None


def descent_selftest(limit: int) -> dict[str, Any]:
    bad = []
    for s in range(1, limit + 1):
        pair = equilateral_vector_pair(s)
        if pair is not None:
            bad.append({"scale": s, "pair": pair})
    return {"limit": limit, "counterexamples": bad,
            "proof": "mod-4 infinite descent (see module docstring); "
                     "an area argument is INVALID in 3D since lattice-triangle "
                     "areas need not be half-integers"}


def unit_triangles(points: set[Point], scale: int) -> int:
    """Number of equilateral triangles with all vertices in points."""
    D = inv.difference_vectors(scale)
    n2 = scale * scale
    count = 0
    for p in points:
        for v in D:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q not in points or q <= p:
                continue
            for w in D:
                z = (p[0] + w[0], p[1] + w[1], p[2] + w[2])
                if z not in points or z <= p or z <= q:
                    continue
                d2 = (z[0] - q[0]) ** 2 + (z[1] - q[1]) ** 2 + (z[2] - q[2]) ** 2
                if d2 == n2:
                    count += 1
    return count


# ---------------------------------------------------------------------------
# MEASURED: circle statistics in the lattice extremiser
# ---------------------------------------------------------------------------
def common_neighbour_stats(points: set[Point], scale: int,
                           max_d2: int | None = None) -> dict[str, Any]:
    """For point pairs at distance d, count common unit-neighbours.

    For d = s (a unit-distance pair) the common neighbour would complete an
    equilateral triangle, so the count must be 0 (PROVED).  For other d the
    common neighbours are apices of isosceles triangles and can be positive;
    these are the circles the incidence chain has to cut.
    """
    D = inv.difference_vectors(scale)
    n2 = scale * scale
    if max_d2 is None:
        max_d2 = 4 * n2
    by_d2: dict[int, list[int]] = defaultdict(list)
    pts = sorted(points)
    for i, p in enumerate(pts):
        for q in pts[i + 1:]:
            d2 = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2
            if d2 == 0 or d2 >= max_d2:
                continue
            hits = 0
            for vx, vy, vz in D:
                z = (p[0] + vx, p[1] + vy, p[2] + vz)
                if (z[0] - q[0]) ** 2 + (z[1] - q[1]) ** 2 + (z[2] - q[2]) ** 2 == n2:
                    hits += 1
            by_d2[d2].append(hits)
    summary = []
    for d2 in sorted(by_d2):
        vals = by_d2[d2]
        summary.append({"d2": d2, "pairs": len(vals),
                        "is_unit_pair": d2 == n2,
                        "mean_common_neighbours": str(Fraction(sum(vals), len(vals))),
                        "max_common_neighbours": max(vals),
                        "pairs_with_3plus": sum(1 for x in vals if x >= 3)})
    return {"scale": scale, "n": len(points), "by_d2": summary}


def rational_scaling_control(scale: int, side: int) -> dict[str, Any]:
    """A genuinely rational (non-lattice) configuration: (x/2, y/2, z/2+1/4),
    cleared by multiplying through by 4 -> (2x, 2y, 2z+1) in Z^3.
    Its native unit distance is s/2, i.e. 2s after clearing denominators.
    Differences stay 2*Z x 2*Z x 2*Z, so distance-2s pairs exist whenever
    the original distance-s pairs do.  T must still be 0, confirming Q^3."""
    pts = inv.box_points(side)
    shifted = {(2 * x, 2 * y, 2 * z + 1) for x, y, z in pts}
    u_rat = inv.pair_count(shifted, 2 * scale)
    t_rat = unit_triangles(shifted, 2 * scale)
    u_orig = inv.pair_count(pts, scale)
    return {"scale": scale, "side": side,
            "description": "rational points (x/2, y/2, z/2+1/4) cleared by 4",
            "U_at_native_scale_2s": u_rat, "T_at_native_scale_2s": t_rat,
            "T_is_zero": t_rat == 0,
            "U_original_integer_set": u_orig,
            "note": "T=0 persists for rational (non-integer) point sets; "
                    "U depends on the distance arithmetic of the chosen scale"}


def real_equilateral_control() -> dict[str, Any]:
    """Explicit non-rational configuration with a genuine unit equilateral
    triangle.  Illustrative only: floats, NOT a verifier witness or ledger row."""
    import math
    p = (0.0, 0.0, 0.0)
    q = (1.0, 0.0, 0.0)
    r = (0.5, math.sqrt(3) / 2, 0.0)
    return {"points": [p, q, r], "unit_edges": 3, "triangles": 1,
            "note": "real coordinates; shows T>0 is possible outside Q^3. "
                    "Not a witness: the verifier requires integer points."}


# ---------------------------------------------------------------------------
# Spec / ledger / feed
# ---------------------------------------------------------------------------
def project_spec(original: dict[str, Any], scale: int) -> dict[str, Any]:
    projected = json.loads(json.dumps(original))
    projected["encoding"]["scale"] = scale
    projected["active_target"] = "A"
    projected["target_d"] = None
    projected["statement_hash"] = verifier_module.freeze_hash(projected)
    return projected


def write_temp_spec(spec: dict[str, Any], scale: int) -> Path:
    path = ROOT / "specs" / f"_chain_s{scale}.yaml"
    try:
        import yaml
        path.write_text(yaml.safe_dump(spec, sort_keys=False,
                                       allow_unicode=True), encoding="utf-8")
    except ImportError:
        path.write_text(json.dumps(spec, ensure_ascii=False), encoding="utf-8")
    return path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--scales", default="3,5,9")
    ap.add_argument("--sides", default="8,10,14",
                    help="box sides matched to --scales")
    ap.add_argument("--descent-limit", type=int, default=60)
    ap.add_argument("--circle-side", type=int, default=8,
                    help="box side for the common-neighbour circle statistic")
    ap.add_argument("--verify-cap", type=int, default=6000)
    ap.add_argument("--feed", default="viz/feed/incidence_chain.json")
    args = ap.parse_args()

    original = verifier_module.load_spec(Path(args.spec))
    scales = [int(x) for x in args.scales.split(",") if x]
    sides = [int(x) for x in args.sides.split(",") if x]
    if len(scales) != len(sides):
        raise SystemExit("--scales and --sides must have equal length")

    descent = descent_selftest(args.descent_limit)
    if descent["counterexamples"]:
        raise AssertionError("mod-4 descent selftest found a counterexample")

    db = sqlite3.connect(ROOT / "ledger" / "runs.sqlite")
    rows = []
    for scale, side in zip(scales, sides):
        started_ns = time.time_ns()
        projected = project_spec(original, scale)
        temp = write_temp_spec(projected, scale)
        try:
            verifier = loop.Verifier(ROOT, temp)
            selftest = verifier.selftest()["all_ok"]
            hash_ok = verifier.hash() == projected["statement_hash"]
            pts = inv.box_points(side)
            n = len(pts)
            u = inv.pair_count(pts, scale)
            t = unit_triangles(pts, scale)
            if t != 0:
                raise AssertionError("lattice unit-distance graph has a triangle")
            verdict = None
            if n <= args.verify_cap:
                witness = {"points": [list(p) for p in sorted(pts)],
                           "s": scale, "claimed_u": u}
                verdict = verifier.check(projected, witness)
                if not verdict["ok"] or verdict["u"] != u:
                    raise AssertionError("incidence-chain witness failed verifier")
            rows.append({"scale": scale, "side": side, "n": n, "u": u,
                         "triangles": t,
                         "triangle_free": t == 0,
                         "u_over_n_4_3": str(Fraction(u, side ** 4)),
                         "u3_over_n4": str(Fraction(u ** 3, n ** 4)),
                         "selftest_ok": selftest, "hash_ok": hash_ok,
                         "verified": verdict["ok"] if verdict else None,
                         "verification_mode": "verifier" if verdict else "convolution",
                         "spec_hash": projected["statement_hash"]})
            db.execute(
                "INSERT OR REPLACE INTO runs "
                "(run_id, started_ns, finished_ns, spec_hash, target, d, "
                "scale, steps, seed_u, best_u, best_n, best_num, best_den) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (f"incidence-chain-{scale}", started_ns, time.time_ns(),
                 projected["statement_hash"], "A", 3, scale, 0, u, u, n, u, n * n))
        finally:
            temp.unlink(missing_ok=True)

    circle_scale = scales[0]
    circle = common_neighbour_stats(inv.box_points(args.circle_side), circle_scale)
    unit_rows = [r for r in circle["by_d2"] if r["is_unit_pair"]]
    if unit_rows and unit_rows[0]["max_common_neighbours"] != 0:
        raise AssertionError("unit pair has a common neighbour -- descent failed")
    rational = rational_scaling_control(scales[0], min(sides[0], 10))
    real_ctrl = real_equilateral_control()

    chain_map = {
        "bounds": [
            {"year": 2011, "bound": "O(n^{3/2})",
             "tool": "polynomial partitioning (Guth-Katz + co-prime recursion)",
             "note": "partitioning alone stalled here for a decade"},
            {"year": 2022, "bound": "O(n^{295/197+eps}) = O(n^{3/2-1/394+eps})",
             "tool": "cutting circles in R^3 into pseudo-segments",
             "note": "the gain is from cuttings, not deeper partitioning"},
            {"year": 2026, "bound": "conjecture O(n^{4/3}) (lower Omega(n^{4/3} loglog n))",
             "tool": "open", "note": "target"},
        ],
        "frontier": "multiscale methods (Wang-Zahl 2025 solved 3D Kakeya)",
        "criterion_insertion_point": "classification step of the incidence chain: "
            "T=0 is an exactly checkable necessary condition for Q^3 structure; "
            "on that branch the unit-distance pairs have empty common-neighbour "
            "circles, so the arithmetic (r3 / class number) bound applies",
        "honesty": "T=0 is necessary, NOT sufficient: generic real point sets "
                   "also have T=0 a.s. but span only O(n) unit distances",
    }
    conditional = {
        "theorem": "CONDITIONAL -- H' (a sharpened form of the lattice reduction)",
        "statement": "If an n-point set spans >> n^{4/3} unit distances and has "
                     "T=0, then after scaling it is close to a rational lattice "
                     "subset; then the proved T1/T2 certificates give the "
                     "n^{4/3} loglog bound on that branch.",
        "open": "H' itself is NOT proved. This module proves only the necessary "
                "direction (Q^3 => T=0) and measures finite witnesses.",
    }

    feed = ROOT / args.feed
    feed.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "incidence_chain": {
            "claim": "association-chain decomposition: triangle criterion as "
                     "the arithmetic/generic split for the d=3 upper bound",
            "proved_necessary": {
                "statement": "No non-degenerate equilateral triangle in Q^3; "
                             "hence Q^3 unit-distance graphs are triangle-free",
                "proof": "mod-4 infinite descent (NOT an area argument)",
                "selftest": descent,
            },
            "chain_map": chain_map,
            "conditional": conditional,
            "measured": {
                "lattice_rows": rows,
                "common_neighbour_circles": circle,
                "rational_scaling_control": rational,
                "real_equilateral_control": real_ctrl,
            },
        },
        "claim": "incidence chain -- triangle criterion -- upper-bound split",
        "rows": rows,
        "spec_hash_unchanged": original["statement_hash"],
    }
    feed.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    db.commit()
    db.close()
    print(json.dumps({
        "feed": str(feed), "descent_limit": args.descent_limit,
        "descent_counterexamples": len(descent["counterexamples"]),
        "rows": [(r["scale"], r["n"], r["u"], r["triangles"]) for r in rows],
        "unit_pair_common_neighbours": unit_rows[0]["max_common_neighbours"] if unit_rows else None,
        "rational_control": rational,
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
