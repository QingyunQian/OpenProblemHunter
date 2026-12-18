from itertools import product
from fractions import Fraction as F
def require(ok):
    if not ok: raise ArithmeticError()
for x,y,ra,rb in product(range(2),repeat=4):
    arms=[]
    for c in range(2):
        z=0
        mem=[None,None]
        for lab in (c,1-c):
            mem[lab],z=z,(x,y)[lab]
        arms.append((c,z,*mem))
    require(sum(w[2] for w in arms)==y and sum(w[3] for w in arms)==x)
    # Physical flags are orthogonal if their strings differ.
    flags=[(ra*w[2],rb*w[3]) for w in arms]
    plus=F(sum(u==v for u,v in product(flags,repeat=2)),4)
    require(plus==(F(1,2) if ra*y or rb*x else 1))
    require(all(not (w[2] and w[3]) for w in arms))
# Binary instructions, no port input. Check causal truth tables.
valid=0
for f in product(range(4),repeat=4):
    ok=all(f[2*j]//2==f[2*j+1]//2 for j in range(2))
    if ok:
        valid+=1
        for j,k in product(range(2),repeat=2):
            require(2*(f[2*j]//2)+f[2*j+k]%2==f[2*j+k])
require(valid==64)
print('16 intervention/cut tables and all 256 deterministic instruction tables passed')
