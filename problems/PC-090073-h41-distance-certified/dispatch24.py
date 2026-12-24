"""Memory- and thread-aware shard partitioning and execution for cutoff 24."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
from subprocess import run
import sys
import threading
import time

QCHUNK = 1 << 28


def make_jobs(plan_path, small_pack=400_000_000, small_c=200_000_000):
    """Return list of (total_qc, max_c, max_q, f, g, lo, hi, nthreads, est_gib)."""
    counts = Counter()
    work = []
    for line in Path(plan_path).read_text().splitlines():
        f, g, q, c = map(int, line.split()[:4])
        pair = (f, g)
        i = counts[pair]
        counts[pair] += 1
        big = (c > small_c) or (q + c > small_pack)
        if not work or work[-1][3:5] != [f, g] or big or work[-1][0] + q + c > small_pack or work[-1][1] > small_c:
            work.append([0, 0, 0, f, g, i, i, 1, 0.0])
        assert work[-1][3:5] == [f, g] and work[-1][6] == i
        work[-1][0] += q + c
        work[-1][1] = max(work[-1][1], c)
        work[-1][2] = max(work[-1][2], q)
        work[-1][6] += 1
    out = []
    for tot, mc, mq, f, g, lo, hi, _, _ in work:
        # Estimate peak RAM in GiB (leftBins 9.5 B/item + rightBins 9.5 B/min(QCHUNK, mq) + 0.6 GiB overhead)
        est_gib = (mc * 9.6 + min(QCHUNK, mq) * 9.6) / (1024 ** 3) + 0.6
        if mc > 1_000_000_000:
            nt = 4 if mq > 1_000_000_000 else 2
        elif mc > 400_000_000:
            nt = 2 if mq > 1_000_000_000 else 1
        else:
            nt = 1
        out.append((tot, mc, mq, f, g, lo, hi, nt, round(est_gib, 2)))
    out.sort(reverse=True)
    return out


def parse_output(text):
    lines = text.splitlines()
    assert lines, "Empty solver output"
    vals = list(map(int, lines[0].split()))
    assert len(vals) == 11, vals
    orbits = lines[1:]
    assert len(orbits) == vals[10], (len(orbits), vals[10])
    assert all(ln.startswith("ORBIT ") for ln in orbits)
    return vals, orbits


def run_queue(binary, w, out_dir, sides, nside, max_threads, reserve_gib, max_mem_gib=None, allow_collect=True):
    plan = Path(f"plan{w}.txt")
    all_jobs = list(enumerate(make_jobs(plan)))
    side_set = set(sides)
    tasks = [j for j in all_jobs if j[0] % nside in side_set]
    out = Path(out_dir)
    out.mkdir(exist_ok=True)
    todo = [j for j in tasks if not (out / f"{j[0]:04d}.out").is_file()]
    if max_mem_gib is None:
        max_mem_gib = 10000.0
    print(f"START sides={sorted(side_set)}/{nside} total_shards={len(all_jobs)} mine={len(tasks)} todo={len(todo)} "
          f"max_threads={max_threads} reserve_gib={reserve_gib} max_mem_gib={max_mem_gib}", flush=True)

    lock = threading.Lock()
    active_threads = 0
    active_gib = 0.0
    active = []
    start = time.monotonic()

    def mem_avail_gib():
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / (1024 * 1024)
        return 100.0

    def execute(item):
        idx, (tot, mc, mq, f, g, lo, hi, nt, gib) = item
        base = out / f"{idx:04d}"
        dest = base.with_suffix(".out")
        cmd = [binary, str(w), str(f), str(g), str(lo), str(hi), "--threads", str(nt)]
        if allow_collect:
            cmd.append("--collect")
        with base.with_suffix(".err").open("w") as err:
            p = run(cmd, stdout=-1, stderr=err, text=True)
        if p.returncode != 0:
            base.with_suffix(".fail").write_text(p.stdout)
            raise RuntimeError(f"Shard {idx} failed rc={p.returncode}: {p.stdout[:300]}")
        vals, orbits = parse_output(p.stdout)
        assert (vals[0], vals[1], vals[2], vals[3] + vals[4]) == (f, g, hi - lo, tot), (item, vals)
        assert vals[5] == vals[6], f"Inconsistent alignment in shard {idx}: {vals}"
        tmp = base.with_suffix(".tmp")
        tmp.write_text(f"{idx} {f} {g} {lo} {hi} " + " ".join(map(str, vals[2:])) + "\n" +
                       "".join(ln + "\n" for ln in orbits))
        os.replace(tmp, dest)
        dt = time.monotonic() - start
        print(f"DONE {idx} ({f},{g}) [{lo},{hi}) nt={nt} q={vals[3]} c={vals[4]} m={vals[5]} "
              f"orb={vals[10]} t={dt:.1f}s", flush=True)
        return nt, gib

    with ThreadPoolExecutor(max_threads) as pool:
        while todo or active:
            if list(out.glob("*.fail")):
                raise RuntimeError("Failure marker detected; aborting")
            for fut in active.copy():
                if fut.done():
                    nt, gib = fut.result()
                    active.remove(fut)
                    with lock:
                        active_threads -= nt
                        active_gib -= gib
            avail = mem_avail_gib()
            launched = False
            i = 0
            while i < len(todo):
                idx, (tot, mc, mq, f, g, lo, hi, nt, gib) = todo[i]
                fits_threads = (active_threads + nt <= max_threads)
                fits_budget = (active_threads == 0) or (active_gib + gib <= max_mem_gib and avail - gib >= reserve_gib)
                if fits_threads and fits_budget:
                    job = todo.pop(i)
                    with lock:
                        active_threads += nt
                        active_gib += gib
                    avail -= gib
                    active.append(pool.submit(execute, job))
                    launched = True
                    continue
                i += 1
            if not launched:
                time.sleep(0.5)
    print(f"FINISHED sides={sorted(side_set)}/{nside} elapsed={time.monotonic()-start:.1f}s", flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        jobs = make_jobs(sys.argv[1])
        print(f"shards={len(jobs)} total_qc={sum(j[0] for j in jobs):,} max_gib={max(j[8] for j in jobs)} "
              f"nt4={sum(j[7]==4 for j in jobs)} nt2={sum(j[7]==2 for j in jobs)} nt1={sum(j[7]==1 for j in jobs)}")
    else:
        sides = [int(x) for x in sys.argv[4].split(",")]
        max_mem = float(sys.argv[8]) if len(sys.argv) > 8 else None
        run_queue(sys.argv[1], int(sys.argv[2]), sys.argv[3], sides, int(sys.argv[5]),
                  int(sys.argv[6]), float(sys.argv[7]), max_mem)
