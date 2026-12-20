"""Compare a full two-copy sum with independently scheduled marked paths.

Replace each ordered slot by I + a_t [hop, .] and follow it by an
arbitrary positive diagonal product.  All arithmetic uses integers.
The common imaginary factor on a hop is replaced by a formal real weight.
The resulting polynomial identity tests the path partition, not the norm
estimates.  Use Python 3 on a remote CPU.
"""
from itertools import product, permutations
from collections import defaultdict, Counter
from random import Random

def schedule(L,T,i,j):
    # At slice t there is a vertical leg after slot t (before 1 for t=0).
    for k in range(1,T+1):
        for dirs in product((-1,1),repeat=k):
            sites=[i]
            for step in dirs:
                sites.append((sites[-1]+step)%L)
            if sites[-1]!=j:
                continue
            for times in permutations(range(1,T+1),k):
                seg=[{}for _ in range(T+1)]
                sign=1
                prev=T+1
                d=-1
                valid=True
                for site,t in zip(sites,times+(T+1,)):
                    dt=1 if t>prev else -1
                    if d!=dt:
                        sign=-sign
                        d=dt
                    for h in range(min(t,prev),max(t,prev)):
                        if site in seg[h]:
                            valid=False
                            break
                        seg[h][site]=sign
                    if not valid:
                        break
                    prev=t
                if valid:
                    bonds={t:(1<<sites[a])|(1<<sites[a+1]) for a,t in enumerate(times)}
                    yield seg,bonds

def check(L,T,seed):
    rng=Random(seed)
    A=sum(1<<i for i in range(0,L,2))
    bonds=[(1<<i)|(1<<((i+1)%L)) for i in range(L)]
    factors=[rng.randint(1,4) for _ in range(T+1)]
    weights=[[rng.randint(1,7) for _ in range(L)]for _ in range(T+1)]
    def evolution(marks,required):
        R={(A,A):1}
        for t in range(1,T+1):
            marked=sum(1<<a for a in marks[t])
            S=defaultdict(int)
            def put(x,y,c):
                for a,v in marks[t].items():
                    if ((x>>a)&1)-((y>>a)&1)!=v:
                        return
                for a,w in enumerate(weights[t]):
                    c*=w**(((x>>a)&1)+((y>>a)&1))
                S[x,y]+=c
            for (x,y),c in R.items():
                if t not in required:
                    put(x,y,c)
                for p in bonds:
                    if t in required:
                        if required[t]!=p:
                            continue
                    elif p&marked:
                        continue
                    coeff=c*factors[t]
                    if p==bonds[-1] and L//2%2==0:
                        coeff=-coeff
                    if x&p not in (0,p):
                        put(x^p,y,coeff)
                    if y&p not in (0,p):
                        put(x,y^p,-coeff)
            R=S
        return R
    full=evolution([{}]*(T+1),{})
    for i,j in [(0,1),(0,2),(0,L-1),(1,1+L//2)]:
        def end(R):
            return Counter({(x,y):v for (x,y),v in R.items()
                            if x^y==(1<<i)|(1<<j) and x&(1<<i) and v})
        total=Counter()
        count=0
        for seg,events in schedule(L,T,i,j):
            total.update(end(evolution(seg,events)))
            count+=1
        exact=end(full)
        assert {p:v for p,v in total.items() if v}==dict(exact)
        print(L,T,seed,i,j,count,len(exact),sum(abs(x) for x in exact.values()))
if __name__=='__main__':
    assert __debug__
    print("L slots seed i j schedules nonzero_pairs sum_abs")
    check(4,6,361)
    check(6,5,119)
    print("All signed terminal matrices agree.")
