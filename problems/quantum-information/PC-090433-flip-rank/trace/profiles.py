"""Enumerate weight spectra at lengths up to 17 under the local moment conditions."""
from collections import Counter
from itertools import combinations

def dot(i,j):
    return (i&j).bit_count() & 1

def spectra(r):
    if r == 1:
        for w in (8,12,14,16):
            yield (w,), (w,)
        return
    n = 2**r
    budget = 17*(n//2)-8*(n-1)
    def extend(last, left, weights):
        vals = tuple(8+weights.get(i,0) for i in range(1,n))
        top = 8-sum(weights.values())
        if top%(n//2)==0:
            # m(x) = (8-sum(delta) + 2 * sum_{s dot x=1} delta_s) / (n/2)
            mult=[]
            for x in range(1,n):
                v=top+2*sum(d for s,d in weights.items() if dot(x,s))
                if v<0 or v%(n//2):
                    break
                mult.append(v//(n//2))
            else:
                yield vals, tuple(mult)
        for s in range(last+1,n):
            for a in (4,6,8):
                if left>=a:
                    yield from extend(s,left-a,dict(list(weights.items())+[(s,a)]))
    yield from extend(0,budget,{})

def summary():
    for r in range(1,6):
        seen = Counter()
        for w,m in spectra(r):
            seen[(sum(m),tuple(sorted(w)),tuple(sorted(m)))] += 1
        for (size,w,m),count in sorted(seen.items()):
            print('rank',r,'size',size, 'spectra',count,'weights',dict(Counter(w)), 'multiplicities',dict(Counter(m)), flush=True)

if __name__=='__main__':
    summary()
