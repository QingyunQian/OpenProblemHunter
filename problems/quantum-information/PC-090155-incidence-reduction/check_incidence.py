"""Finite local checks for the weight-four incidence reduction. Standard library."""
from itertools import product, combinations_with_replacement

# Cell sizes. Across neighboring cells every tail on either side must
# intersect each tail on the other side. Opposite cells need not intersect.
near = ((0,1), (0,2), (1,3), (2,3))
tables = []
for row in product(range(4), repeat=4):
    if any(row[i]*row[j] and max(row[i],row[j])>2 for i,j in near):
        continue
    if row.count(2)>=3 and sum(row)>6:
        continue  # all checks then use the same six sites
    tables.append(row)
assert max(map(sum, tables)) == 6
assert max(a[i]+a[j] for i,j in near for a in tables) == 4
print("Tables passing necessary tests", len(tables))

# Model the four checks after independent relabeling at q,x and T.
# Sites of T are ordered (00,01,10,11). A local Pauli is 1,2,3 or 0 for I.
square = [(1,1,1,1,0,0), (1,1,0,0,1,1),
          (1,2,2,0,2,0), (1,2,0,2,0,2)]
def hits(g,h):
    return sum(1 for a,b in zip(g,h) if a and b and a!=b)
def weight(g):
    return sum(bool(x) for x in g)
def compatible(g):
    return all(hits(g,h)%2 == 0 for h in square)
opposing=[set() for _ in range(3)]
same=set()
for f in product(range(4), repeat=6):
    if not f[0] or weight(f)>4 or not compatible(f):
        continue
    a,x,*tail = f
    t=weight(tail)
    if a==1:
        if x in (1,2):
            # Any further such check differs by a low-weight stabilizer.
            assert weight(f)==4
            assert min(sum(a!=b for a,b in zip(f,g)) for g in square)<=2
        elif x==3:
            assert t==2
        else:
            assert t!=1
        same.add(f)
        continue
    if t==0:
        assert x==3
        opposing[0].add(f)
    elif x==0 and t==2:
        assert tuple(tail) in {(3,0,0,3),(0,3,3,0)}
        opposing[1].add(f)
    else:
        assert weight(f)==4
        opposing[2].add(f)
    if x==3 and t>0:
        assert sum(hits(f[2:],g[2:]) for g in square)>=2
print("Local restrictions on the six square sites", list(map(len,opposing)), len(same))

# Verify the two envelope inequalities up through the preliminary cap.
# No label can have more than 12 and M<=27 before the final counting.
for r in range(2,28):
    pair=max(min(u*(r-u), 3*u, 3*(r-u)) for u in range(r+1))
    assert pair<=2*r-3
    split=max(min(u*(r-u), 6*u, 3*(r-u)) for u in range(r+1))
    assert 7*split<=17*r-27
    if r<=8:
        assert split == [1,2,4,6,9,12,15][r-2]

# Enumerate all possible class sizes surviving the stated necessary tests.
allowed=[]
for c,b,a in combinations_with_replacement(range(10),3):
    if b>=7 and a*b>3*(a+b)+3:
        continue
    m=a+b+c
    if a>=7 and b+c>=7 and 7*a*(b+c)>24*m+27+10*a:
        continue
    allowed.append((a,b,c))
assert max(map(sum,allowed))==18
assert max(a+b for a,b,c in allowed if c==0)==15
print("Largest unsaturated triples", [t for t in allowed if sum(t)==18])
assert max(a+s for a in range(4,13) for s in range(9) if a<=10 or s<=6)==18
print("All finite tests passed")

# Independent CSS test. A Z check at q has three exterior sites when a>=7.
# Each site records the subset of X checks using it. These subsets are
# nonempty, size <=3, with XOR the full a-bit mask. Distinct sites give
# subsets intersecting in at most one index, so all nonsingleton subsets
# identify unique sites. Permit singleton copies freely as a relaxation.
from itertools import combinations
def population(mask):
    return bin(mask).count('1')
for a in (7,8,9):
    all_x=(1<<a)-1
    blocks=[mask for mask in range(1,all_x+1) if population(mask)<=3]
    patterns=[]
    for x,y in combinations(blocks,2):
        z=all_x^x^y
        if z<=y or population(z)>3:
            continue
        if max(population(u&v) for u,v in combinations((x,y,z),2))>1:
            continue
        patterns.append(frozenset(s for s in (x,y,z) if population(s)>=2))
    # A pattern uses at least two nonsingleton sites. Repeated patterns
    # and pairs with two common sites would yield a product of weight <=2.
    assert all(len(p)>=2 for p in patterns)
    patterns=sorted(set(patterns), key=lambda p:tuple(sorted(p)))
    def compatible_blocks(p,r):
        return (len(p&r)<=1 and all(u==v or population(u&v)<=1 for u in p for v in r))
    options=[{i for i in range(len(patterns)) if compatible_blocks(p,patterns[i])} for p in patterns]
    totals=[0]*7
    def search(chosen,remaining):
        depth=len(chosen)
        totals[depth]+=1
        union=set().union(*(patterns[i] for i in chosen))
        if any(sum(x in patterns[i] for i in chosen)>3 for x in union):
            return
        if any(sum((x>>bit)&1 for x in union)>3 for bit in range(a)):
            return
        # Isotropy on q and every exterior site used by an X or Z check.
        max_sites=1+3*a-sum(population(x)-1 for x in union)
        if max_sites < a+depth:
            return
        assert depth+a<=12
        for j in sorted(remaining):
            search(chosen+[j],{i for i in remaining & options[j] if i>j})
    search([],set(range(len(patterns))))
    print("CSS partitions for a =",a,"patterns",len(patterns),"nodes",totals)
print("CSS refinement passed")
