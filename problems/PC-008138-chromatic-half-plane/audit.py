from graphs import graphs
from collections import Counter
from math import gcd
from functools import lru_cache
import sys

def count(g):
    # Expansion in falling factorials by choosing the first independent part.
    memo={0:(1,)}
    def f(s):
        if s in memo:return memo[s]
        i=s&-s
        tail=s^i
        a=[0]*(1+s.bit_count())
        def visit(left,avail):
            for j,c in enumerate(f(left)):a[j+1]+=c
            while avail:
                bit=avail&-avail
                avail^=bit
                visit(left^bit,avail&~g[bit.bit_length()-1])
        visit(tail,tail&~g[i.bit_length()-1])
        memo[s]=tuple(a)
        return memo[s]
    return f((1<<len(g))-1)

def shifted(a,h,k):
    # k^n P(h/k + z), coefficients in descending order
    n=len(a)-1
    p=[a[n]]
    for i in reversed(range(n)):
        b=[0]*(len(p)+1)
        for j,c in enumerate(p):
            b[j]+=k*c
            b[j+1]+=(h-k*i)*c
        b[-1]+=a[i]*k**(n-i)
        p=b
    return p

def test(a,h,k):
    p=shifted(a,h,k)
    while not p[-1]:p.pop()
    if any(i<=0 for i in p):return False
    row=p[::2]
    nxt=p[1::2]
    while nxt:
        if nxt[0]<=0:return False
        z=[nxt[0]*row[i]-row[0]*(nxt[i] if i<len(nxt) else 0) for i in range(1,len(row))]
        d=gcd(*z) or 1
        row,nxt=nxt,[w//d for w in z]
    return True
@lru_cache(maxsize=200000)
def classify(a,d):
    for j in (4,3,2,1,0):
        if test(a,4*d-j,4):return j
    raise AssertionError((a,d))
def main(top):
    totals=Counter()
    examples={}
    num=0
    for g in graphs(top):
        n=len(g)
        d=max(x.bit_count() for x in g)
        a=count(g)
        assert a[-1]==1 and a[-2]==n*(n-1)//2-sum(x.bit_count() for x in g)//2
        k=classify(a,d)
        typ='clique' if a[-2]==0 else 'cycle' if d==2 and all(x.bit_count()==2 for x in g) else 'other'
        assert typ!='clique' or k==0
        totals[n,d,typ,k]+=1
        examples.setdefault((typ,k),(g,a,d))
        num+=1
        if num%25000==0:print('checked',num,flush=True)
    for row in sorted(totals):print(*row,totals[row])
    print('total',num)
    for row in sorted(examples):print(row,examples[row])
if __name__=='__main__':main(int(sys.argv[1]))
