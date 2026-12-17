"""PC-90135. Integer exclusion for all supports of size nine. Python 3.10+."""
from collections import Counter
from itertools import combinations, product
from math import prod, comb, isqrt
from fractions import Fraction as Q

def compositions(n, k):
    if k==0:
        yield ()
        return
    for u in range(n+1):
        for tail in compositions(n-u,k-1):
            yield (u,)+tail

def patterns():
    # Each distance from 5 through 7 must appear either zero times or at
    # least 9-h times in every orientation in which it is present.
    for m in (5,6,7):
        for a in product(range(m,9),repeat=8):
            if min(a)!=m or sum(a)>63: continue
            if any(0<part.count(h)<9-h for h in range(m,8) for part in (a[::2],a[1::2])): continue
            idx=[i for i,g in enumerate(a) if g==8]
            for bonus in compositions(63-sum(a),len(idx)):
                b=list(a)
                for i,v in zip(idx,bonus): b[i]+=v
                yield b

def reject(n,x):
    den=[prod(abs(w-v) for v in x if v!=w) for w in x]
    for h in (5,6,7):
        for parity in (0,1):
            group=[i for i in range(parity,8,2) if x[i+1]-x[i]==h]
            if not group: continue
            # Multiplying by a common positive factor leaves closure unchanged.
            sq=[Q(comb(x[i]+h,h)*comb(n-x[i],h),den[i]*den[i+1]) for i in group]
            if len(group)==9-h:
                weights=[a*prod((x[i]-x[j])**2 for j in group if i!=j) for a,i in zip(sq,group)]
                if len(set(weights))!=1: return 'Vandermonde'
            for k in range(8-h):
                for roots in combinations(group,k):
                    terms=[a*prod((x[i]-x[j])**2 for j in roots) for a,i in zip(sq,group)]
                    M=max(terms)
                    z=[isqrt((q.numerator*M.denominator<<128)//(q.denominator*M.numerator)) for q in terms]
                    if sum(z)+len(z)-1 < (2<<64): return 'polygon'
    return 'survivor'

if __name__=='__main__':
    count=Counter()
    cases=0
    for gaps in patterns():
        v=[0]
        for g in gaps: v.append(v[-1]+g)
        for n in range(v[-1],64):
            for off in range(1+n-v[-1]):
                x=[off+w for w in v]
                cases+=1
                why=reject(n,x)
                count[why]+=1
                if why=='survivor' and count[why]<8: print(n,x)
    print(cases,count)
    assert cases==185600 and count==Counter(Vandermonde=161808,polygon=23792)
    weights=[8*i for i in range(9)]
    assert min(y-x for x,y in zip(weights,weights[1:]))>7
    assert sum(comb(8,i) for i in range(0,9,2))==128
    for k in range(8):
        assert sum((-1)**i*comb(8,i)*(8*i)**k for i in range(9))==0
    print("PASS: N=64, nine weights, moments 0..7, no shifts 1..7")
