#!/usr/bin/env python3
"""
Negative transcript mutation audit for PC-090091.
Verifies that every malformed header, task count, total, q2 row, or status mutation
across all archived transcripts is strictly rejected by validate_transcript().
"""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_all import validate_transcript, verify_code_and_witnesses


def expect_reject(content: str, w: int, valid_q2, desc: str) -> int:
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / f"mut_W{w}.txt"
        p.write_text(content, encoding="utf-8")
        try:
            validate_transcript(p, w, valid_q2)
        except ValueError:
            return 1
        raise AssertionError(f"Mutation NOT rejected (W={w}): {desc}")


def main():
    here = Path(__file__).resolve().parent
    valid_q2 = verify_code_and_witnesses(here)
    tdir = here / "transcripts"
    archived_ws = sorted(int(p.stem.split("_W")[1]) for p in tdir.glob("tr_X_W*.txt"))
    assert archived_ws

    rejected = 0
    for w in archived_ws:
        tr = tdir / f"tr_X_W{w}.txt"
        text = tr.read_text(encoding="utf-8")
        lines = text.splitlines()
        validate_transcript(tr, w, valid_q2)

        # Header & structural mutations
        rejected += expect_reject("", w, valid_q2, "empty")
        rejected += expect_reject("\n".join(lines[1:]), w, valid_q2, "missing comment header")
        rejected += expect_reject(text.replace("PC-090091", "PC-090000"), w, valid_q2, "wrong problem ID")
        rejected += expect_reject(text.replace(f"W {w}", f"W {w + 2}"), w, valid_q2, "wrong W")
        rejected += expect_reject(text.replace("sector X", "sector Z"), w, valid_q2, "wrong sector")
        rejected += expect_reject(text.replace("erasure 1", "erasure 0"), w, valid_q2, "wrong erasure")
        rejected += expect_reject(text.replace("split_depth 6", "split_depth 5"), w, valid_q2, "wrong split_depth")
        rejected += expect_reject(text.replace("status EMPTY", "status WITNESS"), w, valid_q2, "status WITNESS")
        rejected += expect_reject(text + "\nW 2", w, valid_q2, "duplicate header key")

        hdr_end = next(i for i, ln in enumerate(lines) if ln.startswith("q2 "))
        data_lines = lines[hdr_end:]
        assert len(data_lines) == len(valid_q2)

        rejected += expect_reject("\n".join(lines[:-1]), w, valid_q2, "drop last q2 row")
        rejected += expect_reject("\n".join(lines + [data_lines[-1]]), w, valid_q2, "dup last q2 row")
        swapped = lines[:hdr_end] + [data_lines[1], data_lines[0]] + data_lines[2:]
        rejected += expect_reject("\n".join(swapped), w, valid_q2, "swapped q2 rows")

        # Mutate every single q2 row's fields
        for idx in range(len(data_lines)):
            parts = data_lines[idx].split()
            for fi in range(1, 5):
                mut = list(parts)
                mut[fi] = str(int(mut[fi]) + 1)
                ml = list(lines)
                ml[hdr_end + idx] = " ".join(mut)
                rejected += expect_reject("\n".join(ml), w, valid_q2, f"row {idx} field {fi} +1")

            mut = list(parts)
            mut[2] = "-1"
            ml = list(lines)
            ml[hdr_end + idx] = " ".join(mut)
            rejected += expect_reject("\n".join(ml), w, valid_q2, f"row {idx} negative nodes")

    print(f"NEGATIVE TRANSCRIPT AUDIT PASSED: {rejected} / {rejected} malformed transcript variants rejected.")


if __name__ == "__main__":
    main()
