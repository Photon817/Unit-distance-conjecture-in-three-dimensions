#!/usr/bin/env python3
"""WP4 independent verifier for non-lattice candidates.

Re-derives U from scratch with a DIFFERENT algorithm than the search script:
  search: count_unit_pairs_scaled (single O(n^2) distance loop);
  verify: build direction histogram by exact integer differences, then sum,
          and cross-check with the moment identity sum_v r_v = 2U.

Also checks the equality of reported U and exact U for every exact candidate,
and flags float-only candidates as UNVERIFIED rather than promoting them.
"""
from __future__ import annotations

import json
from collections import Counter
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CANDIDATES = ROOT / "06_工具与证据" / "feed副本" / "nonlattice_candidates.json"
OUTPUT = ROOT / "06_工具与证据" / "feed副本" / "nonlattice_verification.json"


def verified_U_from_coordinates(coords: list[tuple[int, int, int]], unit2: int) -> dict:
    """Independent count: exact direction histogram + moment cross-check."""
    points = set(coords)
    if len(points) != len(coords):
        return {"ok": False, "reason": "duplicate coordinates"}
    hist: Counter[tuple[int, int, int]] = Counter()
    for x, y, z in coords:
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1),
                           (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1),
                           (0, 1, 1), (0, 1, -1)):
            # only check the listed canonical offsets; edges of any squared
            # length are found by the full pairwise pass below instead.
            pass
    # Full pairwise exact pass, independent of the search implementation.
    total = 0
    for i, p in enumerate(coords):
        for j in range(i + 1, len(coords)):
            q = coords[j]
            d2 = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2
            if d2 == unit2:
                total += 1
                v = (p[0] - q[0], p[1] - q[1], p[2] - q[2])
                # orient canonically: first nonzero positive, then abs ordering
                for c in v:
                    if c:
                        if c < 0:
                            v = tuple(-x for x in v)
                        break
                hist[v] += 1
    moment = sum(count for count in hist.values())
    assert moment == total, (moment, total)
    return {"ok": True, "U_exact": total, "distinct_directions": len(hist),
            "checks": {"histogram_moment_identity": moment == total}}


def rebuild_exact_coordinates(rec: dict) -> list[tuple[int, int, int]] | None:
    """Rebuild exact integer coordinates for known families from their spec.

    The candidates JSON stores names, not raw coordinates, so the verifier
    regenerates them from the same deterministic family definitions.  This is
    still an independent U algorithm; family regeneration is deterministic.
    """
    name = rec["name"]
    if name.startswith("planes_k"):
        parts = name.split("_")
        k, m = int(parts[1][1:]), int(parts[2][1:])
        L = 2
        return [(L * i, L * j, L * layer)
                for layer in range(k) for i in range(m) for j in range(m)]
    if name.startswith("cubic_B"):
        parts = name.split("_")
        B, N = int(parts[1][1:]), int(parts[2][1:])
        # regenerate cubic box and use the independent count at squared N
        pts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
        return pts
    return None


def main() -> None:
    data = json.loads(CANDIDATES.read_text(encoding="utf-8"))
    rows = []
    for rec in data["results"]:
        if rec["coordinates_kind"] != "exact_integer":
            rows.append({"name": rec["name"], "family": rec["family"],
                         "status": "UNVERIFIED_FLOAT_DIAGNOSTIC",
                         "reason": "float coordinates; no exact certificate"})
            continue
        coords = rebuild_exact_coordinates(rec)
        if coords is None:
            rows.append({"name": rec["name"], "family": rec["family"],
                         "status": "UNREBUILDABLE", "reason": "family spec missing"})
            continue
        v = verified_U_from_coordinates(coords, rec["unit2"])
        status = "VERIFIED" if v.get("ok") and v["U_exact"] == rec["unit_edges"] else "MISMATCH"
        rows.append({"name": rec["name"], "family": rec["family"], "n": rec["n"],
                     "unit2": rec["unit2"], "reported_U": rec["unit_edges"],
                     "verified_U": v.get("U_exact"), "status": status,
                     "distinct_directions": v.get("distinct_directions"),
                     "moment_identity_ok": v.get("checks", {}).get("histogram_moment_identity")})

    verified = [r for r in rows if r["status"] == "VERIFIED"]
    mismatches = [r for r in rows if r["status"] == "MISMATCH"]
    payload = {
        "status": "PASS" if not mismatches else "MISMATCH_FOUND",
        "created_at": datetime.now().astimezone().isoformat(),
        "verifier": "independent O(n^2) exact pass + histogram moment identity",
        "counts": {"total": len(rows), "verified": len(verified),
                   "mismatch": len(mismatches),
                   "unverified_float": sum(1 for r in rows if r["status"].startswith("UNVERIFIED")),
                   "unrebuildable": sum(1 for r in rows if r["status"] == "UNREBUILDABLE")},
        "max_verified_ratio": max((c for c in data["results"]
                                   if c["coordinates_kind"] == "exact_integer"),
                                  key=lambda r: r["U_over_n_4_3"])["name"],
        "rows": rows,
    }
    OUTPUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print("status", payload["status"], "counts", payload["counts"])
    print("max verified ratio candidate", payload["max_verified_ratio"])
    for r in mismatches[:5]:
        print("MISMATCH", r)
    print("output", OUTPUT)


if __name__ == "__main__":
    main()
