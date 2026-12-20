"""Independent low-order recurrence and the complete optimized calculation."""
import sys
from math import comb
import subprocess, os

if not __debug__:
    raise SystemExit("Enable assertions")
last = 9 if sys.argv[1:] == ['quick'] else 11
os.environ.setdefault('OMP_NUM_THREADS','4')
subprocess.run(['g++','-std=c++17','-fopenmp','-O3','-march=native',
                '-DLAST='+str(last),'bell.cpp','-o','bell'],check=True)
out = subprocess.check_output(['./bell'], text=True)
for row in out.splitlines():
    print(row)
assert out.splitlines() == [f'n {i} maximum excess 0' for i in range(1,last+1)]

# Explicit four-dimensional maximization. Do not quotient by any symmetry.
H = {(i,j):[1 if i == j else -1] for i in range(2) for j in range(2)}
for n in range(1,5):
    m = 2**(n-1)
    N = 2*m
    U = {}
    def splits(k):
        for a in range(m+1):
            if 0 <= k-a <= m:
                yield a,k-a
    for p in range(N+1):
        for q in range(N+1):
            cand = []
            for a,b in splits(p):
                for c,d in splits(q):
                    entries = [0]*(n+1)
                    for i in range(n):
                        for j,l in [(a,c),(b,d)]:
                            entries[i] += 3*H[j,l][i]
                            entries[i+1] += 4*H[j,l][i]
                        for j,l in [(a,d),(b,c)]:
                            entries[i] += H[j,l][i]
                    cand.append(entries)
            U[p,q] = list(map(max,zip(*cand)))
    H = U
    for i in range(n+1):
        best = max(H[p,r][i]+H[p,s][i]+H[q,r][i]+H[q,N-s][i]
                   for p in range(N+1) for q in range(N+1)
                   for r in range(N+1) for s in range(N+1))
        assert best == 8**n*(2*comb(n,i)+2*(comb(n-1,i-1) if i else 0))
print("direct all-split all-setting tests through four passed")
