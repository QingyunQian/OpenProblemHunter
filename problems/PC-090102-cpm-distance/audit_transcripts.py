#!/usr/bin/env python3
"""Negative mutation audit for all 14 PC-090102 exact transcripts.

Systematically mutates every row and every integer field of every stored
transcript (tr_Hx_W6..W18, tr_Hz_W6..W18) and asserts that validate_transcript
rejects 100% of corrupted variants.
"""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify_all as va


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active.")

    _, _, E, D = va.load_cpm()
    exp_map = {
        "Hx": va.expected_group_tasks(E),
        "Hz": va.expected_group_tasks(D),
    }

    total_rejected = 0
    for W in va.WEIGHTS:
        for sector in va.SECTORS:
            path = va.TRANSCRIPT_DIR / f"tr_{sector}_W{W}.txt"
            text = path.read_text(encoding="ascii")
            # Baseline genuine transcript must pass
            va.validate_transcript(sector, W, text, exp_map[sector])

            lines = text.splitlines()
            assert len(lines) == 182
            rejected = 0

            # 1. Corrupt header summary fields (6 mutations)
            hdr_toks = lines[0].split()
            for idx in range(4, len(hdr_toks)):
                k, v = hdr_toks[idx].split("=", 1)
                bad_toks = list(hdr_toks)
                if v.isdigit():
                    bad_toks[idx] = f"{k}={int(v) + 1}"
                else:
                    bad_toks[idx] = f"{k}={v}_BAD"
                bad_text = "\n".join([" ".join(bad_toks)] + lines[1:]) + "\n"
                try:
                    va.validate_transcript(sector, W, bad_text, exp_map[sector])
                except (AssertionError, KeyError, ValueError):
                    rejected += 1
                else:
                    raise RuntimeError(f"Undetected header mutation {k} in {path.name}")

            # 2. Mutate every one of the 180 data rows:
            #    - delete row i
            #    - duplicate row i
            #    - increment each of the 8 integer fields by +1
            for i in range(2, len(lines)):
                variants = [
                    lines[:i] + lines[i + 1:],       # missing row
                    lines + [lines[i]],              # duplicate row
                ]
                fields = lines[i].split()
                assert len(fields) == 8
                for col in range(8):
                    mut = list(fields)
                    mut[col] = str(int(mut[col]) + 1)
                    variants.append(lines[:i] + [" ".join(mut)] + lines[i + 1:])
                for var in variants:
                    bad_text = "\n".join(var) + "\n"
                    try:
                        va.validate_transcript(sector, W, bad_text, exp_map[sector])
                    except (AssertionError, KeyError, ValueError):
                        rejected += 1
                    else:
                        raise RuntimeError(
                            f"Undetected row mutation at {path.name} line {i}"
                        )

            expected_for_file = (len(hdr_toks) - 4) + 10 * 180
            assert rejected == expected_for_file, (
                f"{path.name}: rejected={rejected}, expected={expected_for_file}"
            )
            total_rejected += rejected
            print(f"  {path.name}: {rejected} malformed variants rejected")

    print(f"NEGATIVE TRANSCRIPT AUDIT PASSED: {total_rejected:,} malformed variants rejected (100%).")


if __name__ == "__main__":
    main()
