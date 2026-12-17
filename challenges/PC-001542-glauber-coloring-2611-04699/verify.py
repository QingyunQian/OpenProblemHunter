#!/usr/bin/env python3
"""Standalone verification script for the PC-1542 challenge.

Checks:
1. Verbatim catalog fields of PC-001542 at snapshot commit 742c28af8d0e150fa3a8535785bf1d32df3d883c:
   - status == 'open', checked == '2026-11-30'
   - arXiv:2611.04699 (submitted 2026-11-03) is present in sources ONLY with role='restated as open'
   - arXiv:2611.04699 is completely omitted from settled, where the best recorded general-graph
     mixing bound stops at arXiv:2407.04870 (q >= 1.809 Delta for Delta >= 125).
2. High-precision threshold arithmetic comparing 1 + 1/e (arXiv:2611.04699v1 Theorem 1) against
   earlier general-graph and local-sparsity thresholds (1.7408, alpha_0, 1.809, 11/6, 2).
"""

import json
import math
from pathlib import Path


def solve_alpha0() -> float:
    """Solve alpha_0 * ln(alpha_0) = 1 via Newton's method."""
    x = 1.76
    for _ in range(30):
        fx = x * math.log(x) - 1.0
        dfx = math.log(x) + 1.0
        x -= fx / dfx
    assert abs(x * math.log(x) - 1.0) < 1e-15
    return x


def main() -> None:
    here = Path(__file__).resolve().parent
    entry = json.loads((here / "catalog_snapshot_entry.json").read_text(encoding="utf-8"))

    assert entry["id"] == "PC-001542"
    assert entry["no"] == 1542
    assert entry["status"] == "open"
    assert entry["checked"] == "2026-11-30"

    sources = entry.get("sources", [])
    s_2611 = [s for s in sources if "2611.04699" in s.get("url", "")]
    assert len(s_2611) == 1, f"Expected 1 source entry for 2611.04699, got {len(s_2611)}"
    assert s_2611[0]["role"] == "restated as open", f"Unexpected role: {s_2611[0]['role']}"

    settled = entry.get("settled", [])
    settled_urls = [s.get("url", "") for s in settled]
    assert not any("2611.04699" in u for u in settled_urls), "2611.04699 unexpectedly in settled"
    s_2407 = [s for s in settled if "2407.04870" in s.get("url", "")]
    assert len(s_2407) == 1
    assert "1.809 Delta" in s_2407[0]["text"]

    # High-precision threshold comparisons
    yang_const = 1.0 + 1.0 / math.e
    li_ogharan = 1.7408
    alpha_0 = solve_alpha0()
    chen_2407 = 1.809
    vigoda = 11.0 / 6.0
    jerrum = 2.0

    assert 1.0 < yang_const < li_ogharan < alpha_0 < chen_2407 < vigoda < jerrum
    improvement = chen_2407 - yang_const
    assert improvement > 0.4411

    print("PC-1542 verification PASSED:")
    print(f"  Catalog entry: status={entry['status']}, checked={entry['checked']}")
    print(f"  arXiv:2611.04699 in sources with role={s_2611[0]['role']!r}, in settled=False")
    print(f"  Recorded general-graph bound in settled (arXiv:2407.04870): q >= {chen_2407:.3f} * Delta")
    print(f"  arXiv:2611.04699 Theorem 1 bound: q >= (1 + 1/e + gamma) * Delta, 1 + 1/e = {yang_const:.12f}")
    print(f"  Threshold hierarchy: 1 + 1/e ({yang_const:.6f}) < Li-Oveis Gharan ({li_ogharan:.4f}) "
          f"< alpha_0 ({alpha_0:.6f}) < 1.809 < 11/6 ({vigoda:.6f}) < 2")
    print(f"  Unrecorded constant-factor improvement over settled record: {improvement:.6f} * Delta")


if __name__ == "__main__":
    main()
