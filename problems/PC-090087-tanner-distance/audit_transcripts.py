"""Negative mutation tests across all 34 summary rows of PC-090087."""

import runpy
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions (do not run with -O).")

mod = runpy.run_path(str(Path(__file__).with_name("verify.py")))
total_rejected = 0

for stage in mod["SIZES"]:
    lines = (mod["ROOT"] / f"{stage}.txt").read_text().splitlines()
    mod["validate"](stage, "\n".join(lines))
    start_row = 1 if stage == "early" else 0
    rejected = 0
    for i in range(start_row, len(lines)):
        bad = [lines[:i] + lines[i + 1 :], lines + [lines[i]]]
        fields = lines[i].split()
        offset = 1 if fields[0] == "SUMMARY" else 0
        # Mutate bound, size, systems, matches, assignments, at_or_below, boundary
        for j in (1, 2, 4, 6, 7, 8, 9):
            f2 = list(fields)
            f2[offset + j] = str(int(f2[offset + j]) + 1)
            bad.append(lines[:i] + [" ".join(f2)] + lines[i + 1 :])
        for sample in bad:
            try:
                mod["validate"](stage, "\n".join(sample))
            except (AssertionError, KeyError, ValueError):
                rejected += 1
            else:
                raise RuntimeError(f"Undetected mutation in {stage} row {i}")
    expected = 9 * (len(lines) - start_row)
    assert rejected == expected
    total_rejected += rejected
    print(f"{stage}: {rejected} malformed transcript variants rejected")

print(f"Total negative variants rejected: {total_rejected}")
