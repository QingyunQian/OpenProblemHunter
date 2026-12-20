"""Two open four-site blocks, with four cut edges. Rank/unrank simulation."""
import itertools
from functools import lru_cache
from collections import Counter
from verify import dim

# A 2x2 face. Each site has two internal and one cut half-link.
inc=[[1,2],[0,3],[0,3],[1,2]]
@lru_cache(None)
def choices(i,state):
    out=[]
    live={(a,b):c for a,b,c in state}
    new=[j for j in inc[i] if j>i]
    old=[-live[j,i]%3 for j in inc[i] if j<i]
    for ss in itertools.product(range(3),repeat=len(new)+1):
        updated={key:v for key,v in live.items() if key[1]!=i}
        updated.update({(i,j):v for j,v in zip(new,ss)})
        successor=tuple((a,b,v) for (a,b),v in sorted(updated.items()))
        for ix in range(dim(tuple(old)+ss)):
            out.append(((ss,ix),successor))
    return out

@lru_cache(None)
def count(i,state):
    if i==4:
        assert state==()
        return 1
    return sum(count(i+1,q) for _,q in choices(i,state))

def unpack(r):
    state=()
    sites=[]
    for i in range(4):
        for label,nextstate in choices(i,state):
            c=count(i+1,nextstate)
            if r<c:
                state=nextstate
                sites.append(label)
                break
            r-=c
        else: raise ValueError
    assert r==0
    return tuple(sites)

def rank(record):
    total=0
    state=()
    for i,x in enumerate(record):
        for label,nextstate in choices(i,state):
            if label==x:
                state=nextstate
                break
            total+=count(i+1,nextstate)
        else: raise ValueError
    return total

D=count(0,())
assert D==40114
freq=Counter()
for i in range(D):
    record=unpack(i)
    assert rank(record)==i
    freq[tuple(t[-1] for t,m in record)]+=1
dual=lambda b:tuple(-v%3 for v in b)
assert all(freq[b]==freq[dual(b)] for b in freq)
total=sum(freq[b]*freq[dual(b)] for b in freq)
print('exhaustive round trips',D,'boundary words',len(freq),'max count',max(freq.values()))
print('joined physical dimension',total,'frontier count states',count.cache_info().currsize)
assert total==20899576
