"""Cross-check sector and stage totals for the PC-90088 supplement."""
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

root = Path(__file__).resolve().parent
stages = [
    ("small", 35, 7, 140),
    ("eight", 35, 8, 140),
    ("nine", 35, 9, 140),
    ("ten", 34, 10, 140),
    ("ten_five", 35, 10, 364),
    ("eleven", 35, 11, 62),
]
header = "sector bound size src systems max_dim active_matches assignments at_or_below next_weight inserts queries"
for sector in "XZ":
    systems = matches = visits = 0
    for stage, cutoff, count, expected in stages:
        lines = (root / (stage + ".txt")).read_text().splitlines()
        assert len(lines) == 3 and lines[0] == header
        assert [line.split()[0] for line in lines[1:]] == list("XZ")
        row = lines[1 + (sector == "Z")].split()
        assert row[:4] == [sector, str(cutoff), str(count), "L"]
        n, dim, active, assigned, low, next_weight, inserts, queries = map(int, row[4:])
        assert n == expected and inserts > 0 and queries > 0
        assert 0 <= active <= assigned <= active * (1 << dim)
        assert low == 0 and 0 <= next_weight <= assigned
        if cutoff == 34:
            # The six exterior triples cover only the h <= 4 case at 35.
            assert stage == "ten" and next_weight == 0
        systems += n
        matches += active
        visits += assigned
    assert systems == 986
    print(sector, "systems", systems, "active matches", matches, "assignments", visits,
          "qualifying hits through 35", 0)
