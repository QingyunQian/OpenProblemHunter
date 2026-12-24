"""Collect per-shard outputs from run24_bloom / run24_radix into canonical record and orbit files."""
from pathlib import Path
import sys

from dispatch24 import make_jobs


def collect(run_dir, plan_path, rec_out, orb_out):
    d = Path(run_dir)
    if list(d.glob("*.fail")):
        raise RuntimeError(f"Failure markers found in {d}")
    jobs = make_jobs(plan_path)
    rec_lines = []
    orbits = set()
    for idx, (tot, mc, mq, f, g, lo, hi, nt, gib) in enumerate(jobs):
        p = d / f"{idx:04d}.out"
        assert p.is_file(), f"Missing shard {idx}: {p}"
        lines = p.read_text().splitlines()
        vals = list(map(int, lines[0].split()))
        assert len(vals) == 14, (idx, vals)
        assert vals[:5] == [idx, f, g, lo, hi] and vals[5] == hi - lo and vals[6] + vals[7] == tot, (idx, vals)
        assert vals[8] == vals[9] and vals[11] == vals[13], (idx, vals)
        rec_lines.append(lines[0])
        orb_lines = lines[1:]
        assert len(orb_lines) == vals[13], (idx, len(orb_lines), vals[13])
        for ol in orb_lines:
            assert ol.startswith("ORBIT ")
            assert ol not in orbits, f"Duplicate orbit across shards: {ol}"
            orbits.add(ol)
    Path(rec_out).write_text("\n".join(rec_lines) + "\n")
    sorted_orbs = sorted(orbits, key=lambda ln: (int(ln.split()[1]), tuple(map(int, ln.split()[2:]))))
    Path(orb_out).write_text("".join(ln + "\n" for ln in sorted_orbs))
    print(f"Collected {len(rec_lines)} shards from {d} -> {rec_out}, {len(sorted_orbs)} unique orbits -> {orb_out}")


if __name__ == "__main__":
    collect(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
