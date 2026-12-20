"""Run the finite exclusions. No external Python packages."""
from math import comb, prod
import os
import subprocess
import sys

if not __debug__:
    raise SystemExit("Enable assertions")
quick = sys.argv[1:] == ["quick"]
if not quick and len(sys.argv) != 1:
    raise SystemExit("usage: python3 verify.py [quick]")
os.environ.setdefault("OMP_NUM_THREADS", "4")
for alt in [False, True]:
    name = "./alternative" if alt else "./walsh"
    opts = ["-DALTERNATE"] if alt else []
    subprocess.run(["g++", "-std=c++17", "-march=native", "-O3", "-fopenmp",
                    *opts, "magic.cpp", "-o", name], check=True)
    for n, k, count in [(6, 2, 293), (9, 4, 43138019), (10, 4, 606277405)]:
        if quick and n == 10:
            continue
        out = subprocess.check_output([name, str(n), str(k)], text=True)
        row = out.splitlines()[-1].split()
        assert row[::2] == ["full", "ordered", "denominator", "survivors"]
        reps, ordered, passed, left = map(int, row[1::2])
        expected = sum((-1)**(n-i)*comb(n,i) *
                       prod(2**(2*i-j)-2**j for j in range(k)) for i in range(k,n+1))
        assert ordered == expected and reps == count
        assert left == int(n == 6)
        print(name, n, k, "classes", reps, "ordered", ordered, "survivors", left, flush=True)
