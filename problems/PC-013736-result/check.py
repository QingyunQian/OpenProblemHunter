def check(value):
    if not value: raise ArithmeticError("test failed")

# Fair bits U_0,...,U_m with neighboring parities through unflagged binary replacement.
# Endpoints U_0,U_m. Evaluate actual conditional information by enumeration.
from itertools import product
from math import log
from collections import defaultdict
for m in range(1,6):
    for p in (0.1,0.4,0.7,1.0):
        tab=defaultdict(float)
        for u in product((0,1),repeat=m+1):
            for b in product((0,1),repeat=m):
                w=2.**(-m-1)
                for j,t in enumerate(b):
                    w*=((1-p)/2+p*(t==(u[j]^u[j+1])))
                tab[u[0],u[-1],b]+=w
        val=sum(w*log(w*2**(m+2)) for w in tab.values() if w)
        check(-1e-10<=val<=p**m*log(2)+1e-10)
print("Twenty unflagged parity chains checked by full joint enumeration")
