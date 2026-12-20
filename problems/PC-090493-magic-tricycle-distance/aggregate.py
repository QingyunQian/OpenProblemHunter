"""Validate the fixed 1024-way split and record its complete per-prefix-depth counts."""
from pathlib import Path
import hashlib
import sys

if not __debug__:
    raise SystemExit("Enable assertions")

folder = Path(sys.argv[1])
out = Path(sys.argv[2])
prefixes = Path("prefixes").read_bytes()
assert len(prefixes.splitlines()) == 8939
assert len(set(prefixes.splitlines())) == 8939
print("prefix SHA256", hashlib.sha256(prefixes).hexdigest())
rows = []
for i in range(1024):
    assert (folder/f"{i}.prefix").read_bytes() == prefixes
    row = list(map(int, (folder/f"{i}.txt").read_text().split()))
    assert row[:3] == [i, 1024, 8939] and len(row) == 43
    assert row[3] == sum(row[5:]) and 0 <= row[4] <= row[3]
    assert all(c >= 0 for c in row)
    assert row[10] == len(range(i, 8939, 1024))
    if i:
        assert not any(row[5:10])
    rows.append(row)
totals = list(map(sum, zip(*rows)))
assert totals[10] == 8939 and totals[5] == 3
out.write_text("".join(" ".join(map(str, row))+"\n" for row in rows))
print("X cap 38, 1024 shards, 8939 prefixes")
print("nodes", totals[3], "kernel", totals[4], "logical 0")
print("by level", *totals[5:])
print("manifest SHA256", hashlib.sha256(out.read_bytes()).hexdigest())
