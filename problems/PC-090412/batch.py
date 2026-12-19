import sys
from pathlib import Path
from strength import calc, profiles, extra, a


def reps():
    for d in profiles():
        if all(
            d <= tuple(d[(k + i * j) % 8] for j in range(8))
            for k, i in [(4, 1), (sum(a), -1), (sum(a) + 4, -1)]
        ):
            yield "".join(map(str, d))


lst = list(reps())
print(sys.argv[1], lst, flush=True)
for v in sorted(lst, key=lambda t: (sum((int(i) - 3) ** 2 for i in t), t)):
    sys.argv[2] = v
    if "check" in sys.argv:
        if not Path("certs", sys.argv[1] + "_" + v + ".npz").exists():
            continue
    elif Path("certs", sys.argv[1] + "_" + v + ".npz").exists():
        continue
    calc(tuple(map(int, v)), extra)
