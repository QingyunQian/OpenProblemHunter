#!/usr/bin/env python3
"""Deterministic verification of PC-7826 settled[1] and settled[3] defects.

Pass the path to data/commons/p/391.json as argv[1] to verify live against
the catalog file, or run with no arguments to verify the verbatim recorded
strings from commit c0f70e7b87908faa5c1000237659378ba45941ed.
"""
import json
import sys

SETTLED_1_RECORDED = (
    "2026 theoretical model of imaging in a quantum resonator. "
    "Cached abstract and publisher text concern imaging theory; "
    "full publisher PDF unavailable."
)
SETTLED_3_RECORDED = (
    "The demonstrated IFM efficiency \u03b7 \u00bc 14 \x01 1% "
    "(with an overall IFM detection probability of PDP \u00bc 8.2%) "
    "is less than the optimal efficiency (\u03b7o \u00bc 33%) of a "
    "single-pass Mach-Zehnder interferometer using 50=50 beam splitters. "
    "However, it is a significant signal even with an error probability "
    "of PE \u00bc 8.8\u2026"
)


def main() -> None:
    if len(sys.argv) > 1:
        with open(sys.argv[1], "r", encoding="utf-8") as fh:
            card = json.load(fh)["PC-007826"]
        s1 = card["settled"][1]["text"]
        s3 = card["settled"][3]["text"]
    else:
        s1 = SETTLED_1_RECORDED
        s3 = SETTLED_3_RECORDED

    ctrl_positions = [(i, hex(ord(c))) for i, c in enumerate(s3) if ord(c) < 32]
    assert ctrl_positions == [(39, "0x1")], f"Unexpected control chars: {ctrl_positions}"
    assert s3.count("\u00bc") == 4, f"Expected 4 U+00BC glyphs, got {s3.count(chr(0xbc))}"
    assert "50=50" in s3, "Expected corrupted '50=50' ratio"
    assert s3.endswith("PE \u00bc 8.8\u2026"), "Expected mid-number truncation at 8.8..."
    assert "Cached abstract" in s1 and "full publisher PDF unavailable" in s1

    print("VERIFIED PC-7826:")
    print(f"  settled[3] control bytes : {ctrl_positions}")
    print(f"  settled[3] U+00BC count  : {s3.count(chr(0xbc))}")
    print(f"  settled[3] corrupted ratio: '50=50' present, truncated at 'PE \\u00bc 8.8\\u2026'")
    print("  settled[1] leaked remark : 'Cached abstract ... full publisher PDF unavailable.'")


if __name__ == "__main__":
    main()
