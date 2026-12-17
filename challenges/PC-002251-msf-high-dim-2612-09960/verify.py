#!/usr/bin/env python3
"""Standalone verification script for the PC-2251 challenge.

Checks:
1. Verbatim catalog fields of PC-002251 at snapshot commit 742c28af8d0e150fa3a8535785bf1d32df3d883c
   still show status='open', checked='2026-11-30', statement claiming N=infinity is only conjectured,
   checker_scope asking for every d >= 1, and zero mention of arXiv:2612.09960.
2. Sibling entry PC-000934 in the exact same snapshot was already updated on 2026-12-15 to
   status='partially_resolved' citing Bai, Gu & Peres (arXiv:2612.09960, Theorems 1.1 and 1.2).
3. Elementary exponent checks matching arXiv:2612.09960v1 Sec. 1 (invasion & forest decay exponents
   and Newman-Stein square-summability threshold d > 8 vs unconditional Theorem 1.1 threshold d >= 11).
"""

import json
from pathlib import Path


def main() -> None:
    here = Path(__file__).resolve().parent
    p2251 = json.loads((here / "catalog_snapshot_entry.json").read_text(encoding="utf-8"))
    p934 = json.loads((here / "sibling_pc000934_snapshot.json").read_text(encoding="utf-8"))

    # 1. Verify PC-002251 stale fields
    assert p2251["id"] == "PC-002251"
    assert p2251["no"] == 2251
    assert p2251["status"] == "open", f"Unexpected status: {p2251['status']}"
    assert p2251["checked"] == "2026-11-30", f"Unexpected checked date: {p2251['checked']}"

    stmt = p2251["statement"]
    assert "whereas N = infinity is conjectured above a critical dimension d_c (widely expected to be 6 or 8)" in stmt
    assert "for every dimension d >= 1" in stmt
    assert "for every d >= 1" in p2251.get("checker_scope", "")

    sources_text = json.dumps(p2251.get("sources", []))
    settled_text = json.dumps(p2251.get("settled", []))
    assert "2612.09960" not in sources_text, "arXiv:2612.09960 unexpectedly present in PC-2251 sources"
    assert "2612.09960" not in settled_text, "arXiv:2612.09960 unexpectedly present in PC-2251 settled"

    # 2. Verify sibling PC-000934 was already updated in the same catalog snapshot
    assert p934["id"] == "PC-000934"
    assert p934["status"] == "partially_resolved"
    assert p934["checked"] == "2026-12-15"
    assert "2612.09960" in json.dumps(p934.get("sources", []))
    assert "2612.09960" in json.dumps(p934.get("settled", []))
    assert "dimensions 11 and higher" in p934["statement"]
    assert "dimensions 3 through 10" in p934["statement"]

    # 3. Verify dimensional accounting and shell-summability exponents from arXiv:2612.09960v1
    # In Theorem 1.1 & Eq. (1.1): g(x) ~ (1 + |x|)^(4 - d), tau_F(x) ~ (1 + |x|)^(6 - d).
    # Shell of radius n in Z^d has O(n^(d - 1)) vertices, so sum_x g(x)^2 ~ sum_n n^(d - 1 + 2*(4 - d)) = sum_n n^(7 - d),
    # which converges iff 7 - d < -1, i.e., d > 8 (d >= 9).
    for d in range(1, 15):
        shell_exp = (d - 1) + 2 * (4 - d)
        assert shell_exp == 7 - d
        converges = shell_exp < -1
        assert converges == (d >= 9)

    settled_N1 = {1, 2}
    settled_Ninf_uncond = set(range(11, 100))
    open_uncond = [d for d in range(1, 20) if d not in settled_N1 and d not in settled_Ninf_uncond]
    assert open_uncond == [3, 4, 5, 6, 7, 8, 9, 10]
    conditional_on_MF = [7, 8, 9, 10]
    assert all(d in open_uncond and d > 6 for d in conditional_on_MF)

    print("PC-2251 verification PASSED:")
    print(f"  PC-002251: status={p2251['status']}, checked={p2251['checked']}, cites 2612.09960=False")
    print(f"  PC-000934: status={p934['status']}, checked={p934['checked']}, cites 2612.09960=True")
    print("  Unconditionally settled nearest-neighbor dimensions: d in {1, 2} (N=1) and d >= 11 (N=infinity)")
    print(f"  Remaining unconditionally open nearest-neighbor dimensions: {open_uncond}")
    print(f"  Of which conditional on (MF) via Theorem 1.2: {conditional_on_MF}")
    print("  Newman-Stein shell exponent 7 - d < -1 iff d >= 9 (verified for d=1..14).")


if __name__ == "__main__":
    main()
