"""Stronger arithmetic fingerprints for the d=3 lattice-reduction branch.

This continues `incidence_chain.py`, where T=0 (no equilateral triangle in Q^3)
was established as a NECESSARY but far from sufficient criterion.  Here two
strictly stronger, exactly checkable criteria are added.

PROVED L1 (2-adic parity template).
  Let s>=1 and D_s = {v in Z^3 : |v|^2 = s^2}.  Square residues mod 8 are
  {0,1,4}.  If s is odd then s^2 == 1 mod 8, and the only way three residues in
  {0,1,4} sum to 1 mod 8 is one 1 plus two 0's: every v in D_s has EXACTLY ONE
  odd coordinate.  If s is even then s^2 == 0 or 4 mod 8, and no combination
  containing a 1 sums to 0 or 4 mod 8: every v in D_s is even.
  Consequently, for a point set P subset Z^3 with unit distance s:
    * s odd: the edge (p,q) changes exactly one coordinate parity, so the
      F_2^3 parity vector pi(p) = (p mod 2) maps the unit-distance graph into
      the cube Q_3 (edges only between classes at Hamming distance 1), which
      is bipartite (2-colour by the parity of wt(pi)).  This also immediately
      gives T=0, since Q_3 is triangle-free.
    * s even: every edge is inside a single parity class.  Each connected
      component, translated by one of its points and divided by 2, is an
      integer point set at distance s/2; iterate until s is odd.  Hence the
      full unit-distance graph is bipartite as well.
  Therefore EVERY rational point set has a bipartite unit-distance graph.
  This is strictly stronger than T=0: the regular unit pentagon is a 5-cycle
  (T=0 but not 2-colourable), so it is excluded by L1 but not by T alone.

PROVED L2 (spherical additive energy / rhombus identity).
  For P finite put m(v) = |P cap (P+v)| for v in D_s, U = (1/2) sum_v m(v)
  (the unit-distance count), and A = sum_v m(v)^2 (the number of ordered
  rhombi p-p' = q-q' with difference in D_s, i.e. additive energy supported
  on the unit sphere).  Cauchy-Schwarz gives
        4 U^2 = (sum_v m(v))^2 <= |supp(m)| * A <= r_3(s^2) * A,
  hence  A >= 4U^2 / r_3(s^2), with equality iff m(v) is constant over all
  v in D_s.  A near-extremal lattice set is near-equality: measured ratios
  A*r_3/(4U^2) lie in 1.001..1.013, i.e. all difference directions occur with
  almost the same multiplicity.  Note: near-tightness means uniformity of
  multiplicities, not by itself arithmeticity -- a dense random subset also
  has near-uniform m(v).  The ABSOLUTE scale A ~ n^{7/3} is the fingerprint.

MEASURED (finite witnesses, exact integers; verifier-checked where feasible):
  parity classes / bipartiteness / L1 template weights / L2 energy ratio on
  lattice extremisers, on a rational-shift control, and on explicit real
  controls (unit pentagon = non-bipartite T=0; unit equilateral triangle =
  T>0; random reals = T=0 with almost no edges).

CONDITIONAL / OPEN
  H'': if an n-point set spans >> n^{4/3} unit distances, satisfies the L1
  template, AND has A ~ n^{7/3} with near-uniform m(v), then it is close to a
  rational lattice subset, so the T1/T2 certificates of inverse_stability.py
  give the n^{4/3} loglog upper bound.  What is still unproved is precisely
  the implication "many unit distances => L1 + L2 fingerprints": L1 and L2
  are necessary arithmetic branch criteria, not a reduction theorem.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sqlite3
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent


def load_module(name: str, path: Path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


loop = load_module("search_loop_fingerprint", ROOT / "search" / "loop.py")
verifier_module = load_module("verifier_fingerprint", ROOT / "verifiers" / "udhd.py")
inv = load_module("inverse_fingerprint", ROOT / "tools" / "inverse_stability.py")

Point = tuple[int, int, int]


# ---------------------------------------------------------------------------
# PROVED L1
# ---------------------------------------------------------------------------
def template_weight(scale: int) -> int:
    """1 if s odd (edges cross one coordinate parity), 0 if s even."""
    return 1 if scale % 2 else 0


def parity_template_selftest(limit: int) -> dict[str, Any]:
    """Exhaustively check D_s parity weights against the mod-8 prediction."""
    bad = []
    for s in range(1, limit + 1):
        want = template_weight(s)
        for v in inv.difference_vectors(s):
            got = sum(1 for x in v if x & 1)
            if got != want:
                bad.append({"scale": s, "vector": v, "want": want, "got": got})
    return {"limit": limit, "counterexamples": bad,
            "proof": "mod-8 square residues {0,1,4}; see module docstring"}


def observed_parity_weights(points: set[Point], scale: int) -> list[int]:
    D = inv.difference_vectors(scale)
    weights: set[int] = set()
    for p in points:
        for v in D:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in points:
                weights.add(sum(1 for i in range(3) if (p[i] ^ q[i]) & 1))
    return sorted(weights)


def is_bipartite_integer(points: set[Point], scale: int) -> bool:
    """Exact BFS 2-colouring of the integer unit-distance graph."""
    D = inv.difference_vectors(scale)
    adj: dict[Point, list[Point]] = {p: [] for p in points}
    for p in points:
        for v in D:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in adj:
                adj[p].append(q)
    colour: dict[Point, int] = {}
    for root in points:
        if root in colour:
            continue
        colour[root] = 0
        stack = [root]
        while stack:
            p = stack.pop()
            for q in adj[p]:
                if q not in colour:
                    colour[q] = 1 - colour[p]
                    stack.append(q)
                elif colour[q] == colour[p]:
                    return False
    return True


def parity_classes(points: set[Point]) -> dict[str, int]:
    c = Counter((p[0] & 1, p[1] & 1, p[2] & 1) for p in points)
    return {''.join(map(str, k)): v for k, v in sorted(c.items())}


def template_bound(points: set[Point], scale: int) -> dict[str, Any]:
    """L1-induced upper bound on U from the 8 parity classes alone.

    s odd: edges only between classes at Hamming distance 1 (12 cube edges);
           U <= (1/2) sum_{i~j} n_i n_j, maximal at n_i=n/8 => 3n^2/32.
    s even: all edges lie inside a parity class; U <= (1/2) sum_i n_i^2.
    Both are intentionally loose; they certify the TEMPLATE, not the bound.
    """
    c = parity_classes(points)
    n = len(points)
    if scale % 2:
        total = 0
        for key, ni in c.items():
            bits = [int(x) for x in key]
            for i in range(3):
                other = bits[:]
                other[i] ^= 1
                k2 = ''.join(map(str, other))
                total += ni * c.get(k2, 0)
        bound = total // 2
        balanced = 3 * n * n // 32
        kind = "Q3 template (Hamming distance 1)"
    else:
        bound = sum(v * v for v in c.values()) // 2
        balanced = n * n // 16
        kind = "within parity classes (2-adic descent)"
    return {"kind": kind, "class_sizes": c, "bound": bound,
            "balanced_max": balanced,
            "bound_over_n2": str(Fraction(bound, n * n))}


# ---------------------------------------------------------------------------
# PROVED L2
# ---------------------------------------------------------------------------
def energy_stats(points: set[Point], scale: int) -> dict[str, Any]:
    D = inv.difference_vectors(scale)
    mult = []
    for v in D:
        c = 0
        for p in points:
            if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) in points:
                c += 1
        if c:
            mult.append(c)
    u = sum(mult) // 2
    energy = sum(x * x for x in mult)
    r3 = len(D)
    cs = 4 * u * u / r3
    n = len(points)
    return {"u": u, "energy": energy, "r3": r3,
            "support": len(mult), "min_m": min(mult) if mult else 0,
            "max_m": max(mult) if mult else 0,
            "cauchy_schwarz_lower_bound": str(Fraction(4 * u * u, r3)),
            "A_over_CS": str(Fraction(energy * r3, 4 * u * u)) if u else None,
            "A_over_CS_float": energy / cs if cs else None,
            "energy_over_n_7_3": energy / n ** (7 / 3) if n else None}


# ---------------------------------------------------------------------------
# MEASURED controls
# ---------------------------------------------------------------------------
def rational_shift_control(scale: int, side: int) -> dict[str, Any]:
    """(x/2, y/2, z/2+1/4) cleared by 4 -> (2x,2y,2z+1), distance 2s."""
    pts = {(2 * x, 2 * y, 2 * z + 1) for x, y, z in inv.box_points(side)}
    s2 = 2 * scale
    return {"description": "rational points (x/2,y/2,z/2+1/4) cleared by 4",
            "scale": s2, "n": len(pts), "u": inv.pair_count(pts, s2),
            "bipartite": is_bipartite_integer(pts, s2),
            "parity_weights": observed_parity_weights(pts, s2),
            "energy": energy_stats(pts, s2)}


def real_controls() -> dict[str, Any]:
    """Explicit real configurations separating the criteria (not witnesses)."""
    pent = [(1 / (2 * math.sin(math.pi / 5)) * math.cos(2 * math.pi * k / 5),
             1 / (2 * math.sin(math.pi / 5)) * math.sin(2 * math.pi * k / 5), 0.0)
            for k in range(5)]
    edges = sum(
        1 for i in range(5) for j in range(i + 1, 5)
        if abs(sum((pent[i][t] - pent[j][t]) ** 2 for t in range(3)) - 1) < 1e-9)
    unit_cycle_5 = {"name": "regular unit pentagon in R^3",
                    "edges": edges, "triangle_count": 0,
                    "bipartite": False,
                    "note": "T=0 but a 5-cycle: L1 excludes it, T alone does not"}
    tri = {"name": "unit equilateral triangle in R^3", "edges": 3,
           "triangle_count": 1, "note": "T>0: excluded by both L1 and T"}
    rng = random.Random(941)
    cloud = [(rng.random(), rng.random(), rng.random()) for _ in range(400)]
    c_edges = sum(
        1 for i in range(len(cloud)) for j in range(i + 1, len(cloud))
        if abs(sum((cloud[i][t] - cloud[j][t]) ** 2 for t in range(3)) - 1) < 1e-9)
    random_real = {"name": "400 random points in [0,1]^3", "edges": c_edges,
                   "triangle_count": 0,
                   "note": "T=0 and trivially bipartite but only O(1) edges: "
                           "necessity does not imply sufficiency"}
    return {"unit_cycle_5": unit_cycle_5, "equilateral_triangle": tri,
            "random_reals": random_real,
            "caveat": "float coordinates, illustrative only -- NOT verifier witnesses"}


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
    path = ROOT / "specs" / f"_fingerprint_s{scale}.yaml"
    try:
        import yaml
        path.write_text(yaml.safe_dump(spec, sort_keys=False, allow_unicode=True),
                        encoding="utf-8")
    except ImportError:
        path.write_text(json.dumps(spec, ensure_ascii=False), encoding="utf-8")
    return path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--scales", default="3,5,9,6,10,21")
    ap.add_argument("--sides", default="8,12,20,14,22,26")
    ap.add_argument("--parity-limit", type=int, default=60)
    ap.add_argument("--verify-cap", type=int, default=6000)
    ap.add_argument("--feed", default="viz/feed/parity_energy_fingerprint.json")
    args = ap.parse_args()

    original = verifier_module.load_spec(Path(args.spec))
    scales = [int(x) for x in args.scales.split(",") if x]
    sides = [int(x) for x in args.sides.split(",") if x]
    if len(scales) != len(sides):
        raise SystemExit("--scales and --sides must have equal length")

    template = parity_template_selftest(args.parity_limit)
    if template["counterexamples"]:
        raise AssertionError("mod-8 parity template selftest failed")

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
            weights = observed_parity_weights(pts, scale)
            bipartite = is_bipartite_integer(pts, scale)
            if weights != [template_weight(scale)] or not bipartite:
                raise AssertionError("L1 fingerprint violated by a lattice box")
            energy = energy_stats(pts, scale)
            if energy["u"] != u:
                raise AssertionError("energy U disagrees with pair_count")
            bound = template_bound(pts, scale)
            if u > bound["bound"]:
                raise AssertionError("L1 template bound violated")
            verdict = None
            if n <= args.verify_cap:
                witness = {"points": [list(p) for p in sorted(pts)],
                           "s": scale, "claimed_u": u}
                verdict = verifier.check(projected, witness)
                if not verdict["ok"] or verdict["u"] != u:
                    raise AssertionError("fingerprint witness failed verifier")
            rows.append({
                "scale": scale, "side": side, "n": n, "u": u,
                "bipartite": bipartite, "parity_weights": weights,
                "expected_parity_weight": template_weight(scale),
                "template": bound, "energy": energy,
                "u_over_n_4_3": str(Fraction(u, side ** 4)),
                "selftest_ok": selftest, "hash_ok": hash_ok,
                "verified": verdict["ok"] if verdict else None,
                "verification_mode": "verifier" if verdict else "convolution",
                "spec_hash": projected["statement_hash"]})
            db.execute(
                "INSERT OR REPLACE INTO runs "
                "(run_id, started_ns, finished_ns, spec_hash, target, d, "
                "scale, steps, seed_u, best_u, best_n, best_num, best_den) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (f"fingerprint-{scale}-{side}", started_ns, time.time_ns(),
                 projected["statement_hash"], "A", 3, scale, 0, u, u, n, u, n * n))
        finally:
            temp.unlink(missing_ok=True)

    rational = rational_shift_control(scales[0], min(sides[0], 10))
    if rational["bipartite"] is False or rational["parity_weights"] != [
            template_weight(rational["scale"])]:
        raise AssertionError("rational control violated L1")
    controls = {"rational_shift": rational, "real": real_controls()}

    payload = {
        "claim": "2-adic parity template + spherical energy -- arithmetic fingerprints",
        "proved": {
            "L1": "Q^3 unit-distance graphs are bipartite (odd s: F_2^3 cube "
                  "template; even s: 2-adic descent); implies T=0",
            "L2": "A = sum_v m(v)^2 >= 4U^2/r_3(s^2), equality iff m is constant",
            "template_selftest": template,
        },
        "measured": {"lattice": rows, "controls": controls},
        "conditional": {
            "H2": "U >> n^{4/3} + L1 template + A ~ n^{7/3} with near-uniform "
                  "m(v) => near a rational lattice subset => T1/T2 upper bound "
                  "n^{4/3} loglog",
            "status": "OPEN: deriving L1/L2 from the edge count alone is not proved",
        },
        "spec_hash_unchanged": original["statement_hash"],
        "rows": rows,
    }
    feed = Path(args.feed)
    feed.parent.mkdir(parents=True, exist_ok=True)
    feed.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    db.commit()
    db.close()
    print(json.dumps({
        "feed": str(feed), "parity_limit": args.parity_limit,
        "parity_counterexamples": len(template["counterexamples"]),
        "rows": [(r["scale"], r["n"], r["u"], r["bipartite"],
                  round(r["energy"]["A_over_CS_float"], 4),
                  round(r["energy"]["energy_over_n_7_3"], 3)) for r in rows],
        "real_pentagon_bipartite": controls["real"]["unit_cycle_5"]["bipartite"],
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
