"""Finite combinatorial certificates. No input state or pairwise-Markov inference."""
from collections import Counter
from itertools import product, combinations
from random import Random
from math import comb
O=(0,0)
dirs=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def plus(x,y):return (x[0]+y[0],x[1]+y[1])
def N(x):return {plus(x,y) for y in dirs}
def collar(S):return set().union(*(N(x) for x in S))-S
def ball(x,k):
    s={x}
    for _ in range(k):s|=collar(s)
    return s
def path(S):
    if not S:return False
    seen=set()
    stack=[next(iter(S))]
    while stack:
        x=stack.pop()
        if x not in seen:
            seen.add(x)
            stack.extend((N(x)&S)-seen)
    return seen==S
def sector(C,B,A):
    H=collar(C)
    assert path(C) and B<H and path(B) and path(H-B) and not (A&(H|C))
    # the external boundary of the target disk is a single cycle of neighbours
    assert all(len(N(x)&H)==2 for x in H)
def I(a,c,b):
    result=Counter()
    for s,f in [(a|b,1),(b|c,1),(b,-1),(a|b|c,-1)]:result[frozenset(s)]+=f
    return result
def eq(*parts):
    r=Counter()
    for sign,term in parts:
        for k,v in term.items():r[k]+=sign*v
    assert not any(r.values())
def crossing():
    for m in dirs:
        X={O};M={m};B=N(O)&N(m)
        T=N(O)-M-B;A=N(m)-X-B
        assert len(B)==2 and len(T)==len(A)==3
        for x,a,t in [(X,A,T),(M,T,A)]:
            sector(x,B|t,a)
            sector(t,B|x,a)
            eq((1,I(x,a,B)),(-1,I(t,a,B)),(-1,I(x,a,B|t)),(1,I(t,a,B|x)))
        sector(X|M,B|A,ball(O,4)-(X|M|B|A|T))
    print('six oriented adjacent holes, all four sectors, entropy cancellations and bridge shielding PASS')
def local():
    # positive projection directions are the final three lexicographic predecessors
    h=sorted(N(O)&{x for x in dirs if x<O})
    l,r=[x for x in h if len(set(h)&N(x))==1]
    m=next(iter(set(h)-{l,r}))
    for b in (set(),{m}):
        if b:sector({l},b,{r})
        sector({l},b|{O},{r})
        def incr(s):
            t=Counter()
            t[frozenset(s|{O})]+=1
            t[frozenset(s)]-=1
            return t
        eq((1,incr(b|{l,r})),(-1,incr(b|{l})),(-1,incr(b|{r})),(1,incr(b)),
           (-1,I({l},{r},b)),(1,I({l},{r},b|{O})))
    print('local entropy mixed differences with and without the middle cell PASS')
def color(x):return (x[0]-x[1])%3
def support(x):return ball(x,color(x))
def simulate(D):
    got=set()
    active={x for x in D if support(x)<=D}
    for c in range(3):
        for i,j in product(range(5),repeat=2):
            occupied=set()
            for x in sorted(active):
                if color(x)!=c or x[0]%5!=i or x[1]%5!=j:continue
                assert not (occupied&support(x))
                occupied|=support(x)
                assert N(x)&got=={y for y in N(x) if color(y)<c}
                got.add(x)
    assert got==active and all(x in got for x in D if ball(x,2)<=D)
def finite():
    patch=set(product(range(4),range(3)))
    cliques=[set(q) for k in (1,2,3) for q in combinations(patch,k) if all(y in N(x) for x,y in combinations(q,2))]
    random=Random(3131)
    coef=[random.randint(-200,200) for _ in cliques]
    def S(u):return sum(c for c,q in zip(coef,cliques) if q<=u)
    count=0
    for bits in product((0,1),repeat=len(patch)):
        u={x for x,b in zip(sorted(patch),bits) if b}
        simulate(u)
        for x,y in combinations(sorted(u),2):
            if y not in N(x):
                assert S(u)-S(u-{x})-S(u-{y})+S(u-{x,y})==0
                count+=1
    for _ in range(100):
        D={x for x in ball(O,8) if random.random()<.92}
        simulate(D)
    print('4096 truncations, 100 perforated larger masks and',count,'separated singleton identities PASS')
if __name__=='__main__':
    crossing()
    local()
    finite()
