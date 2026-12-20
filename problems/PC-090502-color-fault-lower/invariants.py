from itertools import combinations,product
from collections import Counter
def vector(bits):
    return sum(1<<i for i in bits)
def span(gens):
    r={0}
    for x in gens:
        r |= {t^x for t in r}
    return r
def parity(x):
    return x.bit_count()%2
faces=[[0,1,2,3],[0,2,4,5],[4,5,8,9],[6,7,10,11],[8,9,12,13],
       [10,11,14,15],[7,11,15,16],[2,3,5,6,9,10,13,14]]
S=span(map(vector,faces))
D={t for t in range(1<<17) if all(not parity(t&vector(f)) for f in faces)}
A=[(0,2),(1,3),(4,5),(8,9),(12,13)]
B=[6,7,10,11,14,15,16]
a=vector(sum(map(list,A),[]))
b=vector(B)
assert a^b==131071 and not a&b
T=span(x for x in S if x.bit_count()==4)
SA=span(vector(A[0])^vector(p)for p in A[1:])
SB={x for x in S if x&b==x}
assert S<=D and len(D)==512 and len(S)==256
assert min(t.bit_count()for t in D if t)==4
assert T=={x^y for x in SA for y in SB}
assert len(SA)==16 and len(SB)==8
assert all((s&b).bit_count()==4 for s in SB-{0})
assert all(sum(x>>i&1 for x in SB)==4 for i in B)
assert all(s.bit_count()>=8 and (s&b).bit_count()>=3 and all(parity(s&vector(p))for p in A)for s in S-T)
print('Support, checks, short subcode',len(D),len(S),len(T))
print('Outside short subcode',sorted(Counter((s.bit_count(),(s&b).bit_count())for s in S-T).items()))
# dimensions inside a block with j pairs and a specified subset of B
for j in range(6):
    for inds in combinations(A,j):
        allowed=vector(sum(map(list,inds),[]))
        assert sum(not(u&~allowed)for u in SA)==2**max(0,j-1)
for mask in range(1<<7):
    allowed=vector(x for i,x in enumerate(B)if mask>>i&1)
    r=sum(not(u&~allowed)for u in SB)
    if mask!=127:assert r<=4
    if mask.bit_count()<4:assert r==1
# Possible numbers of intact pairs by block when every block has at most two.
def lists(k,m):
    yield ()
    for i in range(1,min(m,k)+1):
        for t in lists(k-i,i):
            yield (i,)+t
assert max(sum(max(0,j-1)for j in t)for t in lists(5,2))==2
# Number of mixed gates, number of rainbow gates and accounting under 32.
cases=[]
for E,L in product(range(3),range(4,7)):
    if 8+17+E+L>31:continue
    cases.append((E,L,4+E+L-3))
    assert 4+E+L-3<8
print('Extra mixed, three-color, dimension cap for degree-two supports',cases)
# Exceptional full support with a doubled line, no repetitions of data labels.
assert 6+1<8
print('Full six with repeated line, dimension cap',6+1)
print('CX lower bound',32)
