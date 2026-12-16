"""Check two low-weight sector bases, independently of the randomized searches."""
from pathlib import Path
from instance import X,bitset,rank,rebuild
if not __debug__:
    raise RuntimeError("Enable assertions")
def support(path,step):
    for row in Path('trace',path).read_text().splitlines():
        n,w,*v=map(int,row.split())
        if n==step:
            assert w==len(set(v))==len(v)
            assert min(v)>=0 and max(v)<328
            return v
    raise RuntimeError("Missing explicit support")

d=rebuild()
p=d['sector_exchange']
hx,hz=([bitset(row) for row in d[key]] for key in ("hx","hz"))
seeds=[X,support('second-discovery.txt',7214)]
seeds.extend(support('further.txt',i) for i in (38280,47218,79211,119205))
assert all(len(s)==24 for s in seeds)
odd=support('discovery.txt',6672)
assert len(odd)==25
def orbit(s):
    return [sorted(328*j+41*(q//41)+(q%41+t)%41 for q in s)
       for j in range(8) for t in range(41)]
low=[v for s in seeds for v in orbit(s)]
high=orbit(odd)
for name,check,stab,trans in [('X',hz,hx,False),('Z',hx,hz,True)]:
    def encode(v):
        return bitset([p[q] for q in v] if trans else v)
    a,b=([encode(v) for v in vecs] for vecs in (low,high))
    assert len(set(a))==1968
    assert all(v.bit_count()==24 for v in a)
    assert all(v.bit_count()==25 for v in b)
    assert all((q&h).bit_count()%2==0 for q in a+b for h in check)
    small=rank(stab+a)-rank(stab)
    total=rank(stab+a+b)-rank(stab)
    assert (small,total)==(1020,1025)
    # Extract an explicit basis by accepting the first independent
    # vector each time, reducing against stabilizers first.
    piv={}
    def accept(s):
        while s:
            i=s.bit_length()-1
            if i not in piv:
                piv[i]=s
                return True
            s^=piv[i]
        return False
    for v in stab:accept(v)
    assert len(piv)==984
    ids=[i for i,v in enumerate(a+b) if accept(v)]
    assert len(ids)==1025 and sum(i<len(a) for i in ids)==1020
    assert rank(stab+[(a+b)[i] for i in ids])==2009
    print(name,"rank mod stabilizers at 24",small,"after adding 25",total)
    print(name,"basis representatives: weight 24 =",small,"weight 25 =",total-small)
    print(name,"indices selected from weight-25 orbit",*(i-len(a) for i in ids if i>=len(a)))
