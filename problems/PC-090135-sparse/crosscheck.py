"""Independent support enumeration and a second characteristic for the rank check."""
from itertools import product
from pathlib import Path
import runpy

if __name__=='__main__':
    assert __debug__
    # Four gaps per parity. A single gap is at most 63 - 7*5 = 28.
    # Sum of a single parity is at most 63 - 4*5 = 43.
    by_sum={}
    for side in product(range(5,29),repeat=4):
        if sum(side)>43: continue
        if any(0<side.count(h)<9-h for h in (5,6,7)):continue
        by_sum.setdefault(sum(side),[]).append(side)
    allgaps=set()
    pairs=0
    for s,L in by_sum.items():
        for t,R in by_sum.items():
            if s+t>63:continue
            for a in L:
                for b in R:
                    allgaps.add(sum(zip(a,b),()))
                    pairs+=(64-s-t)*(65-s-t)//2
    primary=runpy.run_path(str(Path(__file__).with_name("verify.py")))
    seen=[tuple(g) for g in primary["patterns"]()]
    assert len(seen)==len(allgaps) and set(seen)==allgaps and pairs==185600
    print("independent enumeration",len(seen),"gap vectors",pairs,"supports with totals")
    alternate=runpy.run_path(str(Path(__file__).with_name("rotate.py")))
    prime=1000033
    assert all(prime%j for j in range(2,1001))
    check=alternate['check']
    check.__globals__['P']=prime
    print("second prime",prime)
    for N in (47,48,49):
        for q in range(12,(6 if N<49 else 7),-1):
            assert not check(N,q)
