"""Directly-callable criteria and certificates for the d=3 unit-distance project.

This is the single import point for every proved/measured/conditional statement
produced so far.  Each function returns a plain dict with an explicit
``status`` field: PROVED (exact integer certificate), MEASURED (finite witness),
CONDITIONAL (needs an unproved hypothesis), or REFUTED (counterexample).

Quick use
---------
    import sys; sys.path.insert(0, "tools")
    from certificates import Certificates

    c = Certificates(spec_path="specs/udhd.yaml")
    c.selftest()                      # all exact certificates, one call
    c.degree_bound(points, s)         # T1
    c.box_certificate(s, B)           # T2 + equality case
    c.deficit_identity(points, s, B)  # quantitative stability
    c.parity_fingerprint(points, s)   # L1 (encoding-dependent!)
    c.energy_certificate(points, s)   # L2 (encoding-independent)
    c.commensurability(points, s)     # corrected fingerprint
    c.report(points, s, B)            # all of the above in one dict

IMPORTANT (updated 2026-11-25): the bipartite/triangle-free fingerprint (L1)
holds ONLY inside the perfect-square encoding.  At non-square squared distance
N with v2(N) odd, D3 lattice sets are non-bipartite with U/n^{4/3} up to 1.50
(see ``reverse_implication.py``).  Use ``commensurability`` as the encoding-
independent arithmetic fingerprint.
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent


def _load(name: str, path: Path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    import sys
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


inv = _load("cert_inv", ROOT / "tools" / "inverse_stability.py")
par = _load("cert_parity", ROOT / "tools" / "parity_energy_fingerprint.py")
rev = _load("cert_reverse", ROOT / "tools" / "reverse_implication.py")
verifier = _load("cert_verifier", ROOT / "verifiers" / "udhd.py")

Point = tuple[int, int, int]


class Certificates:
    """Bundle of exact criteria with a single selftest entry point."""

    def __init__(self, spec_path: str | Path | None = None):
        self.spec = verifier.load_spec(Path(spec_path) if spec_path
                                       else ROOT / "specs" / "udhd.yaml")
        self.hash = self.spec["statement_hash"]

    # ---- T1 ---------------------------------------------------------------
    def degree_bound(self, points: set[Point], scale: int) -> dict[str, Any]:
        """PROVED: E_s(P) <= (n-1) r_3(s^2)/2 (degree certificate)."""
        n = len(points)
        r3 = len(inv.difference_vectors(scale))
        u = inv.pair_count(points, scale)
        bound = (n - 1) * r3 // 2
        return {"status": "PROVED", "name": "T1 degree bound",
                "n": n, "scale": scale, "r3": r3, "U": u,
                "bound": bound, "tight_ratio": str(Fraction(u, bound)) if bound else None,
                "holds": u <= bound,
                "proof": "each point has at most r_3(s^2) neighbours"}

    # ---- T2 ---------------------------------------------------------------
    def box_certificate(self, scale: int, side: int) -> dict[str, Any]:
        """PROVED: for P in [0,B)^3, E <= U(s,B); equality iff P is the full box."""
        bound = inv.box_upper_bound(scale, side)
        P = inv.box_points(side)
        u = inv.pair_count(P, scale)
        D = inv.difference_vectors(scale)
        uncovered = []
        for v in D:
            vx, vy, vz = v
            union = set()
            for x in range(max(0, -vx), min(side, side - vx)):
                for y in range(max(0, -vy), min(side, side - vy)):
                    for z in range(max(0, -vz), min(side, side - vz)):
                        union.add((x, y, z))
            if len(union) != inv.window_size(v, side):
                uncovered.append(v)
        return {"status": "PROVED", "name": "T2 box refinement + shape inverse",
                "scale": scale, "side": side, "n": len(P), "U": u,
                "bound": bound, "attains_equality": u == bound,
                "uncovered_vectors": uncovered,
                "u_over_n_4_3": str(Fraction(u, side ** 4)),
                "proof": "|P cap (P+v)| <= prod(B-|v_i|); equality iff P=[0,B)^3"}

    # ---- translation deficit ---------------------------------------------
    def deficit_identity(self, points: set[Point], scale: int,
                         side: int) -> dict[str, Any]:
        """PROVED: Delta(P) = sum_v [w(v) - |P cap (P+v)|] = 2(U_box - E)."""
        P = set(points)
        D = inv.difference_vectors(scale)
        u = inv.pair_count(P, scale)
        bound = inv.box_upper_bound(scale, side)
        delta = 0
        for v in D:
            w = inv.window_size(v, side)
            hits = sum(1 for p in P
                       if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) in P)
            delta += w - hits
        rhs = 2 * (bound - u)
        return {"status": "PROVED", "name": "translation deficit lemma",
                "Delta": delta, "2(U_bound - E)": rhs,
                "identity_holds": delta == rhs,
                "E_over_U": str(Fraction(u, bound)) if bound else None,
                "proof": "sum over v of window minus realised intersection"}

    # ---- L1 (encoding-dependent) -----------------------------------------
    def parity_fingerprint(self, points: set[Point], scale: int) -> dict[str, Any]:
        """PROVED inside perfect-square encoding: bipartite + no triangles."""
        return {"status": "PROVED", "name": "L1 2-adic parity template",
                "scope": "ONLY perfect-square squared distances (verifier encoding)",
                "bipartite": par.is_bipartite_integer(set(points), scale),
                "parity_weights": par.observed_parity_weights(set(points), scale),
                "expected_weight": par.template_weight(scale),
                "caveat": "NOT valid for general N with v2(N) odd -- see "
                          "reverse_implication.py; use commensurability instead"}

    # ---- L2 (encoding-independent) ---------------------------------------
    def energy_certificate(self, points: set[Point], scale: int) -> dict[str, Any]:
        """PROVED for all N: A = sum m(v)^2 >= 4U^2/r_3(s^2)."""
        return {"status": "PROVED", "name": "L2 spherical additive energy",
                "scope": "ALL squared distances, encoding-independent", **par.energy_stats(set(points), scale),
                "proof": "Cauchy-Schwarz: (sum m)^2 <= r_3(s^2) * sum m^2"}

    # ---- corrected fingerprint -------------------------------------------
    def commensurability(self, points: set[Point], scale: int) -> dict[str, Any]:
        """PROVED-computable: Q-rank of the difference module must be <= 3."""
        check = rev.commensurability_check(set(points), scale)
        return {"status": "PROVED", "name": "commensurability fingerprint",
                **check,
                "scope": "encoding-independent; required for T1/T2 to apply"}

    # ---- 2-adic law -------------------------------------------------------
    def two_adic_law(self, limit: int = 120) -> dict[str, Any]:
        law = rev.two_adic_law_selftest(limit)
        return {"status": "PROVED", "name": "2-adic bipartite dichotomy",
                **law}

    # ---- refutation -------------------------------------------------------
    def refutation(self) -> dict[str, Any]:
        feed = json.loads((ROOT / "viz" / "feed" / "reverse_implication.json").read_text())
        return {"status": "REFUTED", "name": "reverse implication counterexamples",
                **feed["refuted"]}

    # ---- verifier ---------------------------------------------------------
    def verify(self, points: list[tuple[int, int, int]], scale: int,
               claimed_u: int | None = None) -> dict[str, Any]:
        """Run the frozen verifier on an encoding-inside witness."""
        import tempfile
        spec = json.loads(json.dumps(self.spec))
        spec["encoding"]["scale"] = scale
        spec["active_target"] = "A"
        spec["target_d"] = None
        spec["statement_hash"] = verifier.freeze_hash(spec)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "spec.yaml"
            try:
                import yaml
                p.write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
            except ImportError:
                p.write_text(json.dumps(spec), encoding="utf-8")
            v = verifier.Verifier(ROOT, p)
            h = v.hash() == spec["statement_hash"]
            st = v.selftest()["all_ok"]
            u = inv.pair_count(set(points), scale)
            verdict = v.check(spec, {"points": [list(x) for x in points],
                                     "s": scale, "claimed_u": u if claimed_u is None else claimed_u})
            return {"status": "MEASURED", "name": "frozen verifier",
                    "hash_ok": h, "selftest_ok": st,
                    "ok": verdict["ok"], "recomputed_u": verdict["u"]}

    # ---- aggregate --------------------------------------------------------
    def report(self, points: set[Point], scale: int, side: int) -> dict[str, Any]:
        pts = set(points)
        return {"status": "MIXED", "n": len(pts), "scale": scale, "side": side,
                "spec_hash": self.hash,
                "T1": self.degree_bound(pts, scale),
                "T2": self.box_certificate(scale, side),
                "deficit": self.deficit_identity(pts, scale, side),
                "L1_encoding_dependent": self.parity_fingerprint(pts, scale),
                "L2_encoding_independent": self.energy_certificate(pts, scale),
                "commensurability": self.commensurability(pts, scale)}

    def selftest(self, limit: int = 120) -> dict[str, Any]:
        """Run every exact certificate on known configurations."""
        cases = []
        law = self.two_adic_law(limit)
        cases.append(("2-adic dichotomy", not law["mismatches"]))
        for s, B in ((3, 8), (5, 12), (9, 20)):
            P = inv.box_points(B)
            t1 = self.degree_bound(P, s)
            t2 = self.box_certificate(s, B)
            df = self.deficit_identity(P, s, B)
            l1 = self.parity_fingerprint(P, s)
            l2 = self.energy_certificate(P, s)
            cm = self.commensurability(P, s)
            cases.append((f"T1 s={s}", t1["holds"]))
            cases.append((f"T2 s={s}", t2["attains_equality"] and not t2["uncovered_vectors"]))
            cases.append((f"deficit s={s}", df["identity_holds"]))
            cases.append((f"L1 s={s}", l1["bipartite"] and
                          l1["parity_weights"] == [l1["expected_weight"]]))
            cases.append((f"L2 s={s}", l2["A_over_CS_float"] >= 1 - 1e-9))
            cases.append((f"commensurable s={s}", cm["commensurable"]))
        ref = self.refutation()
        cases.append(("refutation present", "best_nonbipartite" in ref))
        return {"all_ok": all(ok for _, ok in cases),
                "cases": [{"name": name, "ok": ok} for name, ok in cases],
                "spec_hash": self.hash}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", default=str(ROOT / "specs" / "udhd.yaml"))
    ap.add_argument("--limit", type=int, default=120)
    args = ap.parse_args()
    print(json.dumps(Certificates(args.spec).selftest(args.limit),
                     ensure_ascii=False, indent=2))
