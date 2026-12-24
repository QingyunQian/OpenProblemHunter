"""Check all low-degree schedules, projection ranks, and trace counters."""
from instance import rebuild,rank,bitset
from itertools import combinations
from collections import defaultdict,Counter
from math import comb,prod
from pathlib import Path
if not __debug__:raise RuntimeError("Assertions required")
d=rebuild()
h=d['hz']
cols=[sum(1<<j for j,row in enumerate(h) if q in row)for q in range(2993)]
L=cols[:328]
assert rank(L)==123
for m in (1,2,3):
    for a in combinations(range(8),m):
        u=[L[j*41+t] for j in a for t in range(41)]
        assert rank(u)==40*m+sum(j<3 for j in a)
print('Classical columns: every 1, 2 and 3-polynomial rank checked')
# The left block of H_X on the first output column (light arrays).
# Its 123 rows have generator image given by multiplication by A*.
rows=[d['hx'][41*(8*k)+t] for k in range(3) for t in range(41)]
assert all(all(q>=2624 or q//41%8==0 for q in r) for r in rows)
for m in (0,1,2):
    for a in combinations(range(8),m):
        u=[bitset(q for q in r if q<2624 and q//328 not in a) for r in rows]
        assert rank(u)==123-sum(j<3 for j in a)
print('All row deletions of sizes 0, 1 and 2 checked')
def size(p):
    if not any(p):return 1
    assert max(p)<41
    x=prod(comb(41,j)for j in p)
    assert x%41==0
    return x//41
seen=defaultdict(set)
batches=probes=inserts=0
counters={}
for line in Path('plan12.txt').read_text().splitlines():
    f,g,q,t,x,num,*tabs=line.split()
    f,g,q,t,num=map(int,(f,g,q,t,num))
    assert 0<=f<g<8 and len(tabs)==num
    a=tuple(map(int,x))
    assert q==size(a)
    table=0
    for y in tabs:
        b=tuple(map(int,y))
        assert len(a)==len(b)==8 and max(a+b)<=4 and max(sum(a),sum(b))<=7
        assert not any(i*j for i,j in zip(a,b))
        v=tuple(i+j for i,j in zip(a,b))
        assert v[f]==v[g]==0
        seen[f,g].add(v)
        table+=size(b)
    assert table==t
    batches+=1;probes+=q;inserts+=t
    counters[f,g]=(batches,probes,inserts)
total=0
for bars in combinations(range(20),8):
    v=[y-x-1 for x,y in zip((-1,)+bars,bars)]
    if any(i%2 for i in v[:3]):continue
    f=v.index(max(v));v[f]=-1
    g=v.index(max(v));v[f]=v[g]=0
    assert tuple(v) in seen[min(f,g),max(f,g)]
    total+=1
for s in Path('classical.log').read_text().splitlines():
    f,g,n,a,b,m,c,z=map(int,s.split())
    assert counters.pop((f,g))==(n,a,b)
    assert c<=m and c<=z<=c*8
assert not counters
print('Classical weight schedules through 12:',total,'patterns,',batches,'batches,',probes,'probes,',inserts,'inserts')
small=[r for r in Path('small.log').read_text().splitlines() if not r.startswith('EX')]
direct=sum(comb(368-i,k)for i in range(0,369,41)for k in range(4))
assert small[0]==f'Small Y: {direct}' and len(small)==57
step=1+3*8*(1+327)+3*8*328+6*8*comb(328,2)+8*328*328
for n,tri in enumerate(combinations(range(8),3),1):
    a,b,c,r,t,m=map(int,small[n].split())
    assert (a,b,c)==tri and m==direct and t==n*step
    mat=[sum(1<<((q-2624)//123*41+q%41) for q in z if q>=2624)
        for j in tri for z in h[123*j:123*j+41]]
    assert rank(mat)==r>=120
print('Heavy: direct placements',direct,'triple placements',56*step)
mid=[r for r in Path('mid.log').read_text().splitlines() if not r.startswith('EX')]
assert len(mid)==16
for i,row in enumerate(mid):
    phase,j,v,p,candidates=row.split()
    assert phase==('M01' if i%2==0 else 'M2') and int(j)==i//2
assert int(candidates)==34110273
# Verify choices of anchors, number of vanishing components, and the
# maximum component size induced by the constraints.
assert all(0<=col<1<<123 for col in L)
M=(1<<41)-1
def parts(x):return [(x>>(41*k))&M for k in range(3)]
assert all(all(parts(x)) for x in L)
assert all(parts(x^y).count(0)<=1 for x,y in combinations(L,2))
for y in range(5,25):
 for a in range(19):
  for b in range(a,19):
   for c in range(b,19):
    if a+b+6*c+y>24:continue
    if a==0 and y<=6:
        pass
    elif a+b+c<=3:
        assert (a,b,c)in {(0,0,0),(0,0,1),(0,0,2),(0,1,1),(0,1,2),(1,1,1)}
    else:
        assert c==2 and y<=10
        if 1 not in (a,b,c) and y>=9:assert a==0
print('Medium: top-three and anchor constraints checked, candidate visits',candidates)
# No word of a classical kernel through weight 24 can be concentrated
# on one polynomial and at most three bits elsewhere.
for i in range(8):
    piv={}
    for v in L[41*i:41*(i+1)]:
        while v:
            b=v.bit_length()-1
            if b in piv:v^=piv[b]
            else:piv[b]=v;break
    rules=sorted(piv.items(),reverse=True)
    def normal(v):
        for b,r in rules:
            if v>>b&1:v^=r
        return v
    ext={normal(c)for q,c in enumerate(L)if q//41!=i}
    assert len(ext)==287 and 0 not in ext
    assert all(x^y not in ext for x,y in combinations(ext,2))
print('One free polynomial and one to three outside bits excluded at all eight choices')
