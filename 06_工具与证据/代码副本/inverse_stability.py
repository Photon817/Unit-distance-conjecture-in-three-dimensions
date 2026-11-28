"""Upper-bound / inverse-theorem probes for the d=3 unit-distance problem.

This module deliberately separates three logical levels and labels every row:

  PROVED (exact, in the lattice category)
    T1  Degree certificate:  E_s(P) <= (n-1) * r3(s^2) / 2 for every finite
        P subset Z^3, since each point has at most r3(s^2) unit neighbours.
    T2  Box-refined certificate: if P is contained in a side-B integer box,
        then for every difference vector v,
            |P cap (P+v)| <= prod_i (B - |v_i|),
        hence  E_s(P) <= (1/2) sum_{|v|^2=s^2} prod_i (B-|v_i|) =: U(s,B).
        Equality holds iff P is the whole box.  This is a genuine shape-inverse
        inside a fixed container, and the deficit U-E is an exact integer that
        measures "how far from full" the set is in the translate-averaged
        sense.  No floating point enters the certificate.

  MEASURED (finite witnesses, exact integers, no theorem claimed)
    M1  Coordinate-compression test.  D_s is NOT a down-set, so the naive
        axis compression is expected to fail; the tool reports the actual
        number of decreases instead of assuming monotonicity.
    M2  Perturbation stability: move a fraction delta of the points by one
        lattice step, keep n fixed, and record E/E0 and the inverse gap
        U/E.  This quantifies rigidity of the extremal configuration.
    M3  Non-lattice / unstructured controls at matched n: random subsets of
        the same box, and random lattice points in a wider box.

  HYPOTHESIS (not proved here)
    H   Every near-extremal configuration in R^3 is, after scaling, close to
        a subset of a lattice with diameter O(n^(1/3)).  T1+T2 plus the
        class-number bound on r3(s^2) would then give the conjectured upper
        bound n^(4/3) loglog n.  The step R^3 -> lattice is the open part.

Every scale gets the same per-scale spec projection + verifier selftest used
by the construction tools.  All counts are exact integers; floats appear only
in display fields derived from exact ratios.
"""
from __future__ import annotations

import argparse
import json
import random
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


loop = load_module("search_loop_inv", ROOT / "search" / "loop.py")
verifier_module = load_module("verifier_inv", ROOT / "verifiers" / "udhd.py")
cn = load_module("class_number_inv", ROOT / "tools" / "class_number_layer.py")

Point = tuple[int, int, int]


# ---------------------------------------------------------------------------
# Exact primitives
# ---------------------------------------------------------------------------
def difference_vectors(scale: int) -> list[Point]:
    return cn.sphere3(scale * scale)


def pair_count(points: set[Point], scale: int) -> int:
    """E_s(P) = (1/2) * sum_{v in D_s} |P cap (P+v)|, exact integer."""
    twice = 0
    for vx, vy, vz in difference_vectors(scale):
        for px, py, pz in points:
            if (px + vx, py + vy, pz + vz) in points:
                twice += 1
    if twice % 2:
        raise AssertionError("unit-distance count must be even")
    return twice // 2


def translate_sum(points: set[Point], scale: int) -> int:
    """Twice E_s(P): sum_{v in D_s} |P cap (P+v)|."""
    return 2 * pair_count(points, scale)


def window_size(v: Point, side: int) -> int:
    """Number of v-translates of a side-B box that stay inside it."""
    return max(0, side - abs(v[0])) * max(0, side - abs(v[1])) * max(0, side - abs(v[2]))


def box_upper_bound(scale: int, side: int) -> int:
    """U(s,B) = (1/2) sum_{|v|^2=s^2} prod(B-|v_i|), exact (T2)."""
    total = sum(window_size(v, side) for v in difference_vectors(scale))
    if total % 2:
        raise AssertionError("box upper bound must be even")
    return total // 2


def translate_deficit(points: set[Point], scale: int, side: int) -> int:
    """Delta(P) = sum_v [w(v) - |P cap (P+v)|] = 2(U - E), exact integer.

    PROVED stability identity: E/U = 1 - Delta/(2U).  If Delta = 0 then for
    every v the translate intersection equals its window, hence
        P superset of union_v (box cap (box-v)).
    When that union is the whole box, P is forced to be the full box: the
    equality case of the shape inverse is exact, not asymptotic.
    """
    deficit = 0
    for v in difference_vectors(scale):
        w = window_size(v, side)
        hits = sum(1 for p in points
                   if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) in points)
        deficit += w - hits
    return deficit


def deficit_equality_case(scale: int, side: int) -> dict[str, Any]:
    """Check the geometric condition that makes Delta=0 force P=full box."""
    box = box_points(side)
    covered: set[Point] = set()
    for v in difference_vectors(scale):
        for p in box:
            q = (p[0] - v[0], p[1] - v[1], p[2] - v[2])
            if q in box:
                covered.add(q)
    return {"scale": scale, "side": side,
            "union_of_translate_windows_is_box": covered == box,
            "uncovered_sites": len(box - covered),
            "conclusion": "Delta=0 forces P=full box" if covered == box
                          else "Delta=0 only forces P to contain the covered sites"}


def degree_upper_bound(n: int, scale: int) -> int:
    """(n-1)*r3(s^2)/2, exact (T1)."""
    return (n - 1) * len(difference_vectors(scale)) // 2


def box_points(side: int) -> set[Point]:
    return {(x, y, z) for x in range(side) for y in range(side) for z in range(side)}


def exponent_bracket(u: int, n: int) -> int:
    e, power = 0, 1
    while power * n <= u:
        power *= n
        e += 1
    return e


# ---------------------------------------------------------------------------
# M1: coordinate compression (a candidate inverse that FAILS on the sphere)
# ---------------------------------------------------------------------------
def compress_axis(points: set[Point], axis: int) -> set[Point]:
    """Standard (axis, down)-compression: each fibre keeps its cardinality
    but occupies the lowest available positions on that axis."""
    fibres: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for p in points:
        key = tuple(p[j] for j in range(3) if j != axis)
        fibres[key].append(p[axis])
    out: set[Point] = set()
    for key, coords in fibres.items():
        coords.sort()
        for rank, _old in enumerate(coords):
            q = list(key)
            q.insert(axis, rank)  # fibre moves to positions 0,1,...,k-1
            out.add((q[0], q[1], q[2]))
    return out


def compression_trial(scale: int, side: int, n: int, seed: int) -> dict[str, Any]:
    rng = random.Random(seed)
    universe = sorted(box_points(side))
    before = set(rng.sample(universe, n))
    u_before = pair_count(before, scale)
    after = before
    for axis in (0, 1, 2, 0, 1, 2):
        after = compress_axis(after, axis)
    u_after = pair_count(after, scale)
    return {"scale": scale, "side": side, "n": n, "seed": seed,
            "u_before": u_before, "u_after": u_after,
            "delta": u_after - u_before,
            "monotone": u_after >= u_before,
            "fixed_point": after == before}


# ---------------------------------------------------------------------------
# M2: perturbation stability
# ---------------------------------------------------------------------------
def point_degrees(points: set[Point], scale: int) -> dict[Point, int]:
    deg = {p: 0 for p in points}
    for vx, vy, vz in difference_vectors(scale):
        for p in points:
            if (p[0] + vx, p[1] + vy, p[2] + vz) in points:
                deg[p] += 1
    return deg


def delete_fraction(points: set[Point], fraction: float, seed: int,
                    scale: int, mode: str) -> set[Point]:
    """Delete a fraction of points from the exact extremizer (full box).

    A saturated box has no vacant neighbour, so local moves are a no-op and
    a near-full box with random holes is not a local optimum (small moves can
    INCREASE its edge count).  Deletion from the true extremizer is the honest
    stability probe: it gives a guaranteed edge loss and a clean baseline.
    """
    rng = random.Random(seed)
    k = max(1, int(fraction * len(points)))
    if mode == "delete-random":
        removed = rng.sample(sorted(points), k)
    elif mode == "delete-top-degree":
        deg = point_degrees(points, scale)
        removed = [p for p, _ in sorted(deg.items(), key=lambda kv: (-kv[1], kv[0]))[:k]]
    else:
        raise ValueError(mode)
    return points - set(removed)


def stability_curve(scale: int, side: int, fractions: list[float],
                    trials: int) -> dict[str, Any]:
    base = box_points(side)
    u0 = pair_count(base, scale)
    bound = box_upper_bound(scale, side)
    assert u0 == bound, "full box must attain T2 with equality"
    n = len(base)
    rows = []
    for mode in ("delete-random", "delete-top-degree"):
        for frac in fractions:
            ratios, gaps, deficits = [], [], []
            for t in range(trials):
                seed = 1000 * scale + int(frac * 1000) + t
                q = delete_fraction(base, frac, seed, scale, mode)
                uq = pair_count(q, scale)
                defi = translate_deficit(q, scale, side)
                if defi != 2 * (bound - uq):
                    raise AssertionError("deficit identity Delta=2(U-E) failed")
                ratios.append(Fraction(uq, u0))
                gaps.append(Fraction(bound, uq))
                deficits.append(defi)
            mean_ratio = sum(ratios, Fraction(0)) / len(ratios)
            mean_gap = sum(gaps, Fraction(0)) / len(gaps)
            rows.append({"mode": mode, "delta": frac, "trials": trials,
                         "u0": u0, "bound": bound, "n": n,
                         "removing": max(1, int(frac * n)),
                         "mean_E_over_E0": str(mean_ratio),
                         "mean_inverse_gap": str(mean_gap),
                         "mean_E_over_E0_float": float(mean_ratio),
                         "mean_inverse_gap_float": float(mean_gap),
                         "mean_deficit": sum(deficits) // len(deficits),
                         "deficit_identity_checked": True,
                         "random_deletion_baseline": (1 - frac) ** 2})
    return {"scale": scale, "side": side, "n": n, "u0": u0,
            "box_bound_U": bound, "baseline_inverse_gap": "1 (tight extremizer)",
            "theorem": "MEASURED -- finite witness, not an asymptotic statement",
            "note": "delete-top-degree removes the most connected sites; "
                    "the gap to delete-random measures degree heterogeneity",
            "rows": rows}


# ---------------------------------------------------------------------------
# M3: unstructured controls at matched n
# ---------------------------------------------------------------------------
def random_control(scale: int, side: int, n: int, seed: int) -> dict[str, Any]:
    rng = random.Random(seed)
    universe = sorted(box_points(side))
    pts = set(rng.sample(universe, n))
    u = pair_count(pts, scale)
    return {"kind": "random-subset-of-box", "scale": scale, "side": side,
            "n": n, "u": u, "seed": seed,
            "E_over_box_bound": str(Fraction(u, box_upper_bound(scale, side)))}


def additive_energy(points: set[Point]) -> int:
    """E_+(P) = sum_v r_{P-P}(v)^2, exact; only used on small controls."""
    counts: dict[Point, int] = defaultdict(int)
    for p in points:
        for q in points:
            counts[(p[0] - q[0], p[1] - q[1], p[2] - q[2])] += 1
    return sum(c * c for c in counts.values())


# ---------------------------------------------------------------------------
# Spec projection, ledger, feed
# ---------------------------------------------------------------------------
def project_spec(original: dict[str, Any], scale: int) -> dict[str, Any]:
    projected = json.loads(json.dumps(original))
    projected["encoding"]["scale"] = scale
    projected["active_target"] = "A"
    projected["target_d"] = None
    projected["statement_hash"] = verifier_module.freeze_hash(projected)
    return projected


def write_temp_spec(spec: dict[str, Any], scale: int) -> Path:
    path = ROOT / "specs" / f"_inverse_s{scale}.yaml"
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
    ap.add_argument("--scales", default="9,21")
    ap.add_argument("--box-sides", default="20,47",
                    help="side B for each scale, comma separated (matched order)")
    ap.add_argument("--compression-n", type=int, default=90)
    ap.add_argument("--compression-trials", type=int, default=40)
    ap.add_argument("--stability-fractions", default="0.02,0.05,0.10,0.20")
    ap.add_argument("--stability-trials", type=int, default=4)
    ap.add_argument("--control-scale", type=int, default=9)
    ap.add_argument("--control-side", type=int, default=20)
    ap.add_argument("--verify-cap", type=int, default=5000)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--feed", default="viz/feed/inverse_stability.json")
    args = ap.parse_args()

    original = verifier_module.load_spec(Path(args.spec))
    scales = [int(x) for x in args.scales.split(",") if x]
    sides = [int(x) for x in args.box_sides.split(",") if x]
    if len(sides) != len(scales):
        raise SystemExit("--box-sides must match --scales in length")
    fractions = [float(x) for x in args.stability_fractions.split(",") if x]

    db = sqlite3.connect(ROOT / "ledger" / "runs.sqlite")
    certificate_rows: list[dict[str, Any]] = []
    selftest_rows: list[dict[str, Any]] = []

    for scale, side in zip(scales, sides):
        started_ns = time.time_ns()
        projected = project_spec(original, scale)
        temp = write_temp_spec(projected, scale)
        try:
            verifier = loop.Verifier(ROOT, temp)
            selftest = verifier.selftest()["all_ok"]
            hash_ok = verifier.hash() == projected["statement_hash"]
            n = side ** 3
            u_box = box_upper_bound(scale, side)
            u_deg = degree_upper_bound(n, scale)
            # Independent O(n^2) verifier check on the full-box witness.
            verdict = None
            if n <= args.verify_cap:
                pts = [[x, y, z] for x in range(side)
                       for y in range(side) for z in range(side)]
                verdict = verifier.check(projected, {"points": pts, "s": scale,
                                                     "claimed_u": u_box})
                if not verdict["ok"] or verdict["u"] != u_box:
                    raise AssertionError("box certificate failed verifier check")
            # T2 sharpness: enumerate the full box independently.
            exact_u = pair_count(box_points(side), scale)
            if exact_u != u_box:
                raise AssertionError("T2 sharpness check failed")
            row = {
                "theorem": "PROVED -- T1/T2 exact integer certificates",
                "scale": scale, "side": side, "n": n,
                "r3_s2": len(difference_vectors(scale)),
                "u_box": u_box, "u_degree_bound": u_deg,
                "tightness_vs_degree": str(Fraction(u_box, u_deg)),
                "u_over_n_4_3": str(Fraction(u_box, side ** 4)),
                "u3_over_n4": str(Fraction(u_box ** 3, n ** 4)),
                "integer_exponent_bracket": exponent_bracket(u_box, n),
                "selftest_ok": selftest, "hash_ok": hash_ok,
                "verified": verdict["ok"] if verdict else None,
                "verification_mode": "verifier" if verdict else "convolution",
                "spec_hash": projected["statement_hash"],
            }
            certificate_rows.append(row)
            selftest_rows.append({"scale": scale, "selftest": selftest,
                                  "hash_ok": hash_ok})
            db.execute(
                "INSERT OR REPLACE INTO runs "
                "(run_id, started_ns, finished_ns, spec_hash, target, d, "
                "scale, steps, seed_u, best_u, best_n, best_num, best_den) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (f"inverse-cert-{scale}-{side}", started_ns, time.time_ns(),
                 projected["statement_hash"], "A", 3, scale, 0,
                 u_deg, u_box, n, u_box, n * n))
        finally:
            temp.unlink(missing_ok=True)

    # M1: compression trials on every scale (small n so exact counting is fast).
    compression_rows = []
    for scale in scales:
        side = min(sides[scales.index(scale)], scale + 3)
        for t in range(args.compression_trials):
            compression_rows.append(compression_trial(
                scale, side, min(args.compression_n, side ** 3 // 3),
                7000 + 100 * scale + t))
    decreases = [r for r in compression_rows if r["delta"] < 0]
    per_scale = {str(sc): sum(1 for r in compression_rows
                              if r["scale"] == sc and r["delta"] < 0)
                 for sc in scales}
    explicit = None
    if 3 in scales:
        p_ex = {(2, 0, 0), (4, 2, 1), (6, 0, 0)}
        q_ex = compress_axis(p_ex, 0)
        explicit = {"scale": 3, "before_u": pair_count(p_ex, 3),
                    "after_u": pair_count(q_ex, 3),
                    "before": sorted(p_ex), "after": sorted(q_ex),
                    "note": "axis compression destroys two length-3 edges"}
    # Nearest-neighbour control: for D_1 (the Z^3 grid graph) axis compression
    # is the classical edge-isoperimetric shifting and should be monotone.
    grid_rows = [compression_trial(1, 6, 20, 30000 + t)
                 for t in range(args.compression_trials)]
    compression_summary = {
        "theorem": "MEASURED -- D_s is not a down-set; coordinate compression "
                   "is NOT monotone for s>=3, so a naive shifting proof of "
                   "the shape inverse fails. For s=1 (grid graph) shifting "
                   "survives; the obstruction is arithmetic, not geometric.",
        "trials": len(compression_rows), "decreases": len(decreases),
        "decreases_per_scale": per_scale,
        "s1_grid_decreases": sum(1 for r in grid_rows if r["delta"] < 0),
        "s1_grid_trials": len(grid_rows),
        "min_delta": min(r["delta"] for r in compression_rows),
        "max_delta": max(r["delta"] for r in compression_rows),
        "explicit_counterexample": explicit,
        "examples": decreases[:5],
    }

    # M2: stability of the first certificate witness.
    s0, B0 = scales[0], sides[0]
    stability = stability_curve(s0, B0, fractions, args.stability_trials)
    equality_cases = [deficit_equality_case(sc, bb)
                      for sc, bb in zip(scales, sides)]
    proved_lemma = {
        "theorem": "PROVED -- exact translate-deficit stability in the lattice category",
        "statement": "For P subset [0,B)^3, Delta(P)=sum_v[w(v)-|P cap (P+v)|] "
                     "= 2(U(s,B)-E_s(P)) >= 0, so E/U = 1 - Delta/(2U). "
                     "If Delta=0 and the translate windows cover the box, P is "
                     "exactly the full box (checked per scale below).",
        "equality_cases": equality_cases,
    }

    # M3: unstructured controls at the matched n of the first witness.
    n0 = B0 ** 3
    controls = [random_control(s0, 2 * B0, n0, 9100 + t) for t in range(5)]
    energy_rows = []
    small_side = min(B0, 8)
    small_n = min(n0, 250)
    pts = set(random.Random(4242).sample(sorted(box_points(small_side)), small_n))
    energy_rows.append({"kind": "random-subset", "n": small_n,
                        "additive_energy": additive_energy(pts),
                        "u": pair_count(pts, s0) if s0 * s0 <= small_side ** 2 else None})
    full_small = box_points(small_side)
    energy_rows.append({"kind": "full-small-box", "n": len(full_small),
                        "additive_energy": additive_energy(full_small),
                        "u": pair_count(full_small, s0) if s0 * s0 <= small_side ** 2 else None})

    # Conditional theorem constants: max_{t<=S} r3(t^2)/t from exact CRT formula.
    crt = load_module("crt_for_inverse", ROOT / "tools" / "crt_discriminant.py")
    inert = crt.primes_inert(24)
    s_prod, max_g = 1, 0.0
    for p in inert:
        s_prod *= p
        g = float(crt.r3_square(s_prod) / s_prod)
        max_g = max(max_g, g)
    conditional = {
        "theorem": "CONDITIONAL -- T1 + class-number bound, assuming diameter O(n^(1/3))",
        "statement": "E <= (n/2) * max_{t<=S} r3(t^2) ; if S <= K n^(1/3) then "
                     "E <= (K/2) * max_g * n^(4/3) (up to the loglog factor in max_g)",
        "max_g_measured_at_k24": max_g,
        "note": "3e^gamma = 5.347... is the measured limiting constant of "
                "max_g / loglog(s^2); the rigorous constant comes from class-number "
                "bounds in the literature and is not asserted here.",
        "open_step": "H: arbitrary R^3 sets reduce to a scaled lattice. NOT PROVED here.",
    }

    feed = ROOT / args.feed
    feed.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "inverse_stability": {
            "claim": "upper-bound stability / inverse probes: proved certificates, "
                     "measured rigidity, conditional theorem, open lattice-reduction step",
            "t1_t2": "PROVED -- see certificate rows",
            "translate_deficit_lemma": proved_lemma,
            "m1_compression": compression_summary,
            "m2_stability": stability,
            "m3_controls": controls,
            "additive_energy": energy_rows,
            "conditional": conditional,
            "hypothesis": "H -- near-extremal R^3 sets are lattice-like; open",
        },
        "claim": "upper-bound certificates -- E <= (n/2) max r3(t^2) and "
                 "E <= (1/2) sum_{v in D_s} prod(B-|v_i|)",
        "selftest": selftest_rows,
        "rows": certificate_rows,
        "spec_hash_unchanged": original["statement_hash"],
    }
    feed.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    db.commit()
    db.close()
    print(json.dumps({
        "feed": str(feed), "certificates": len(certificate_rows),
        "compression_decreases": compression_summary["decreases"],
        "compression_total": compression_summary["trials"],
        "stability_first": stability["rows"][0],
        "control_u_mean": sum(c["u"] for c in controls) / len(controls),
        "conditional_max_g": conditional["max_g_measured_at_k24"],
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
