"""Reproduce the H41 cutoff-20 exclusion in a fresh temporary directory."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
PY = [sys.executable, "-BIS"]


def check_files():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split()
        if sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Digest mismatch for {name}")


def run(cmd, cwd):
    return subprocess.run(cmd, cwd=cwd, check=True, stdout=subprocess.PIPE).stdout


def compare(data, name):
    if data != (ROOT / name).read_bytes():
        raise ValueError(f"Replay differs from {name}")


def replay(base, name, records, workers):
    # Every fresh process handles one free pair, split into large and small
    # tables. A single large job runs at a time, separate from small jobs.
    shutil.copyfile(ROOT / name, base / "plan20.txt")
    costs = Counter()
    for row in (base / "plan20.txt").read_text().splitlines():
        f, g, q, t, *_ = row.split()
        costs[f+g+str(int(int(t) > 15000000))] += int(q)+2*int(t)
    expected = {s[:3]: s[4:] for s in (ROOT / records).read_bytes().splitlines()}
    if set(expected) != {j.encode() for j in costs}:
        raise ValueError("Job IDs differ")

    def one(j):
        data = run(["./search", *j], base).strip()
        if data != expected[j.encode()]:
            raise ValueError(f"{name} job {j} differs from {records}")
        print(name, j, data.decode(), flush=True)
        return j.encode()+b" "+data+b"\n"

    out = []
    for large in ("1", "0"):
        items = [j for j, _ in costs.most_common() if j[-1] == large]
        with ThreadPoolExecutor(1 if large == "1" else workers) as pool:
            out.extend(pool.map(one, items))
    merged = b"".join(sorted(out))
    compare(merged, records)
    (base / records).write_bytes(merged)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="Omit the exhaustive jobs")
    parser.add_argument("--jobs", default=1, type=int, help="Parallel small-table jobs")
    opts = parser.parse_args()
    if opts.jobs < 1:
        parser.error("--jobs must be positive")
    check_files()
    with TemporaryDirectory() as td:
        base = Path(td)
        for name in ("make20.py", "plan.py", "search.cpp"):
            shutil.copyfile(ROOT / name, base / name)
        compare(run(PY+[ROOT / "instance.py"], base), "instance.txt")
        compare((base / "columns.txt").read_bytes(), "columns.txt")
        print("H41 reconstruction and weight-24 witnesses passed.", flush=True)
        run([sys.executable, "-BS", "make20.py"], base)
        compare((base / "plan20.txt").read_bytes(), "plan20.txt")
        compare(run(PY+[ROOT / "genextra.py"], base), "extra20.txt")
        audit = PY+[ROOT / "audit.py", "--extra"]
        checked = run(audit, base)
        compare(checked, "audit.txt")
        print(checked.decode(), end="", flush=True)
        compare(run(PY+[ROOT / "positive.py"], base), "positive.txt")
        print("Positive controls passed.", flush=True)
        if opts.quick:
            print("Quick checks passed. Exhaustive jobs skipped.")
            return
        run(["g++", "-std=c++20", "-O3", "-march=native", "search.cpp", "-o", "search"], base)
        replay(base, "plan20.txt", "records.txt", opts.jobs)
        replay(base, "extra20.txt", "extra_records.txt", opts.jobs)
        compare(run(audit+["records.txt", "--extra-records", "extra_records.txt"], base), "audit.txt")
        print("PASS. The H41 classical code has no nonzero word through weight 20.")


if __name__ == "__main__":
    main()
