"""Self-contained verification driver for PC-090073 (exact C_24, 8*C_24 classes, d_X=d_Z=24)."""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
from shutil import copy
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Assertions must stay enabled")

HERE = Path(__file__).resolve().parent
PLAN24_SHA256 = "5d6445d6c3145c453b03fa2ee46839c445ea81081d05cb904d48b9a704825b26"


def check_dual_agreement(rec_a, rec_b):
    rows_a = [list(map(int, ln.split())) for ln in Path(rec_a).read_text().splitlines()]
    rows_b = [list(map(int, ln.split())) for ln in Path(rec_b).read_text().splitlines()]
    assert len(rows_a) == len(rows_b), (len(rows_a), len(rows_b))
    pair_a, pair_b = Counter(), Counter()
    tot_a = [0] * 9
    tot_b = [0] * 9
    for a, b in zip(rows_a, rows_b, strict=True):
        # Every single counter (idx, f, g, lo, hi, k, q, c, matches, consistent,
        # assignments, owned, other, orb_cnt) must agree bit-for-bit because
        # compare_hit / eval_pair_idx verify exact 41-bit determinant equality.
        assert a == b, (a, b)
        pair_a[a[1], a[2]] += a[13]
        pair_b[b[1], b[2]] += b[13]
        for i in range(9):
            tot_a[i] += a[5 + i]
            tot_b[i] += b[5 + i]
    assert pair_a == pair_b, (pair_a, pair_b)
    print(f"Dual-engine agreement PASS across {len(rows_a)} shards and all 28 free pairs!")
    print(f"  Engine 1 (Bloom, m1, high-pivot): batches={tot_a[0]} Q={tot_a[1]} C={tot_a[2]} "
          f"matches={tot_a[3]} consistent={tot_a[4]} assignments={tot_a[5]} owned={tot_a[6]} other={tot_a[7]} orbits={tot_a[8]}")
    print(f"  Engine 2 (Radix, m2, low-pivot):  batches={tot_b[0]} Q={tot_b[1]} C={tot_b[2]} "
          f"matches={tot_b[3]} consistent={tot_b[4]} assignments={tot_b[5]} owned={tot_b[6]} other={tot_b[7]} orbits={tot_b[8]}")
    print("  Per-pair canonical orbit counts:", {f"({k[0]},{k[1]})": v for k, v in sorted(pair_a.items()) if v})


def run_audit(mode, jobs, skip_spectrum):
    import audit24
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for fn in ("replan24.py", "dispatch24.py", "audit24.py", "columns.txt", "check12.log",
                   "solver_bloom.cpp", "solver_radix.cpp"):
            copy(HERE / fn, work / fn)
        (work / "spectrum").mkdir()
        for fn in ("plan12.txt",):
            copy(HERE / "spectrum" / fn, work / "spectrum" / fn)

        print("=== [1/6] Cyclotomic factorization & algebraic checks ===")
        audit24.check_cyclotomic_factors()

        print("=== [2/6] Regenerate plan24.txt and verify SHA-256 + coverage + uint64 bounds ===")
        subprocess.run([sys.executable, "-BS", "replan24.py", "24", "2000000000", "plan24.txt"],
                       cwd=work, check=True)
        digest = sha256((work / "plan24.txt").read_bytes()).hexdigest()
        assert digest == PLAN24_SHA256, f"plan24 SHA-256 mismatch: {digest}"
        print(f"plan24.txt SHA-256 verified: {digest}")
        plan_jobs = audit24.audit_schedule(work / "plan24.txt")

        print("=== [3/6] Compile both independent C++20 engines & run controls/planted tests ===")
        cpp = ["g++", "-std=c++20", "-O3", "-march=native", "-pthread", "-D_GLIBCXX_ASSERTIONS", "-Wall", "-Wextra"]
        for name in ("solver_bloom", "solver_radix"):
            subprocess.run([*cpp, f"{name}.cpp", "-o", name], cwd=work, check=True)
            audit24.check_controls(work / name, work)

        print("=== [4/6] Audit records24_bloom.txt, records24_radix.txt, and cross-engine agreement ===")
        check_dual_agreement(HERE / "records24_bloom.txt", HERE / "records24_radix.txt")

        print("=== [5/6] Independently verify all C_24 orbits and all 8*C_24 logical classes (X & Z) ===")
        c24, pp, totals = audit24.verify_orbits_and_classes(
            HERE / "records24_bloom.txt", HERE / "c24_orbits.txt", plan_jobs, HERE / "spectrum"
        )
        # Re-check Engine 2 record file identically against c24_orbits.txt
        c24_r, pp_r, _ = audit24.verify_orbits_and_classes(
            HERE / "records24_radix.txt", HERE / "c24_orbits.txt", plan_jobs, HERE / "spectrum"
        )
        assert c24 == c24_r and pp == pp_r

        # Check malformed transcript rejection (sanity test on audit24.verify_orbits_and_classes)
        bad_rec = work / "bad_rec.txt"
        raw_lines = (HERE / "records24_bloom.txt").read_text().splitlines()
        rejected = 0
        for label, mutated in (
            ("missing_shard", raw_lines[1:]),
            ("dup_shard", raw_lines + [raw_lines[0]]),
            ("bad_consistent", [" ".join([*raw_lines[0].split()[:9], str(int(raw_lines[0].split()[9]) + 1), *raw_lines[0].split()[10:]])] + raw_lines[1:]),
        ):
            bad_rec.write_text("\n".join(mutated) + "\n")
            try:
                audit24.verify_orbits_and_classes(bad_rec, HERE / "c24_orbits.txt", plan_jobs, HERE / "spectrum")
            except AssertionError:
                rejected += 1
                continue
            raise RuntimeError(f"Failed to reject corrupted transcript: {label}")
        print(f"Corrupted transcript rejection PASS ({rejected}/3 rejected)")

        if not skip_spectrum:
            print("=== [6/6] Replay mixed-support quantum reduction (spectrum/run.sh) ===")
            subprocess.run(["sh", "run.sh"], cwd=HERE / "spectrum", check=True)
        else:
            print("=== [6/6] Skipped spectrum/run.sh (--skip-spectrum) ===")

        if mode == "full":
            print("=== [FULL] Replaying both engines over all shards ===")
            for eng in ("solver_bloom", "solver_radix"):
                subprocess.run([sys.executable, "-BS", "dispatch24.py", f"./{eng}", "24",
                                f"run_{eng}", "0", "1", str(jobs), "10", "1000"], cwd=work, check=True)
                subprocess.run([sys.executable, "-BS", str(HERE / "collect24.py"),
                                f"run_{eng}", "plan24.txt", f"rec_{eng}.txt", f"orb_{eng}.txt"],
                               cwd=work, check=True)
                assert (work / f"rec_{eng}.txt").read_bytes() == (HERE / f"records24_{eng.split('_')[1]}.txt").read_bytes()
                assert (work / f"orb_{eng}.txt").read_bytes() == (HERE / "c24_orbits.txt").read_bytes()
            print("FULL dual-engine replay matched byte for byte!")

        print(f"PASS PC-090073-certified: d_X = d_Z = d = 24, C_24 = {c24}, 8*C_24 = {8*c24} min-weight classes/sector")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", nargs="?", choices=("audit", "full"), default="audit")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--skip-spectrum", action="store_true")
    args = p.parse_args()
    run_audit(args.mode, args.jobs, args.skip_spectrum)


if __name__ == "__main__":
    main()
