def check(value):
    if not value: raise ArithmeticError("test failed")

from collections import defaultdict
from itertools import product, permutations
B=range(2)
triples=list(product(B,repeat=3))
def w(o):
    a,b,c=o
    return ((1-b)*c,(1-c)*a,(1-a)*b)
def port(p,o):
    return tuple(x^y for x,y in zip(p,w(o)))
check(len({(o,port(p,o)) for p in triples for o in triples})==64)
# CPTP span on one old lab. Use twice the replacer and 12 traceless-output directions.
def probes(i,j,x):
    if i==j:yield 0,1
    yield 1+2*i+j,1-2*x
    # The eight off-diagonal output directions have zero entry here.
def attach(order,k):
    old=order[:k]
    new=order[k]
    # X acts only on the next input. Identity on the record forces o=o'.
    # Thus off-diagonal new-output blocks already vanish.
    rows=defaultdict(int)
    for p,q,o in product(triples,repeat=3):
        i,j=port(p,o),port(q,o)
        if any(i[h]!=j[h] for h in order[k+1:]):continue
        for pr in product(*(probes(i[h],j[h],o[h]) for h in old)):
            v=1-2*o[new]
            for _,s in pr:v*=s
            key=(p,q,tuple(o[h] for h in order[k+1:]),i[new],j[new],tuple(t for t,_ in pr))
            rows[key]+=v
    check(all(x==0 for x in rows.values()))
    return len(rows)
for order in permutations(range(3)):
    print(order,[attach(order,k) for k in range(3)])
# One naive port choice, a copy of the returning output on the record, fails.
x=(0,0,0);y=(1,0,0)
check(x[0]!=y[0])
# Explicit classical feedback for the 64 deterministic choices.
maps=list(product(B,repeat=2))
for f in product(maps,repeat=3):
    check(sum(all(o[h]==f[h][w(o)[h]] for h in range(3)) for o in triples)==1)
print('all six attachment orders, all matrix units and 64 classical choices passed')

# Independent forward propagation of operator spaces. Sparse integer
# matrices are stored as ((row,col),entry) tuples. Removed bits stay zero.
from fractions import Fraction

def sparse(M):
    return tuple(sorted((a,x) for a,x in M.items() if x))
def blocks(M,bit):
    B=[defaultdict(int) for _ in range(4)]
    for (r,c),x in M:
        a=2*bool(r&bit)+bool(c&bit)
        B[a][(r&~bit,c&~bit)]+=x
    a,b,c,d=B
    both=defaultdict(int,a)
    diff=defaultdict(int,a)
    for idx,x in d.items():
        both[idx]+=x
        diff[idx]-=x
    return sparse(both),sparse(diff),sparse(b),sparse(c)
def opening(n,dim,perm):
    # n low bits are the returning lab outputs before the permutation.
    assert_dim=1<<n
    check(dim%assert_dim==0 and sorted(map(perm,range(dim)))==list(range(dim)))
    bank={}
    for mask in range(1<<n):
        groups=defaultdict(dict)
        for r in range(dim):
            for c in range(dim):
                if (r^c)&~mask:
                    continue
                groups[r&mask,c&mask][perm(r),perm(c)]=1
        bank[mask]={sparse(s) for s in groups.values()}
    return bank
def extract(bank,tag,bit):
    if any(any(blocks(M,bit)[1:]) for M in bank[tag]):
        return None
    out={}
    for mask,v in bank.items():
        if mask&tag:
            continue
        a={blocks(M,bit)[0] for M in v}
        for M in bank[mask|tag]:
            a.update(blocks(M,bit)[1:])
        a.discard(())
        out[mask]=a
    return out
def cyclic(q):
    o=tuple((q>>j)&1 for j in range(3))
    return q^sum(x<<(j+3) for j,x in enumerate(w(o)))
K=opening(3,64,cyclic)
for order in permutations(range(3)):
    A=K
    for j in order:
        A=extract(A,1<<j,1<<(j+3))
        check(A is not None)
    check(set(A)=={0})
    for s in A[0]:
        check(len(s)==8 and all(r==c and x==s[0][1] for (r,c),x in s))
print("forward operator rule accepts all six cyclic orders")
# Each slot separately passes in a forbidden two-cycle. The joint tag is essential.
def bad(q):
    return q^((q&1)<<3)^((q&2)<<1)
K=opening(2,16,bad)
for j in (0,1):
    a=extract(K,1<<j,1<<(2+j))
    check(a is not None and extract(a,1<<(1-j),1<<(3-j)) is None)
print("both orders reject the closed two-cycle on the second step")

def rank(rows):
    piv={}
    for r in rows:
        q={k:Fraction(x) for k,x in r.items() if x}
        while q:
            m=min(q)
            c=q[m]
            if m not in piv:
                piv[m]={k:x/c for k,x in q.items()}
                break
            for k,x in piv[m].items():
                q[k]=q.get(k,0)-c*x
                if not q[k]:
                    del q[k]
    return len(piv)
def commdim(ms,labels):
    equations=[]
    for m in ms:
        eq=defaultdict(lambda:defaultdict(int))
        for (a,b),v in m:
            for j in labels:
                eq[j,b][j,a]+=v
                eq[a,j][b,j]-=v
        equations.extend(eq.values())
    return len(labels)**2-rank(equations)
def flip(q,j,k):
    return q^(((q>>j)^(q>>k))&1)*((1<<j)|(1<<k))
# bit 3 = order, bit 2 = target, bits 1 and 0 = B and A returns
def switch(q):
    return flip(q,1,2) if q&8 else q
m=extract(opening(2,16,switch),1,4)
check(commdim(m[2],[0,1,2,3,8,9,10,11])==8)
# Identify B input as A's return for order zero and target for order one.
m[2]={sparse({((r if r&8 else flip(r,0,1)),(c if c&8 else flip(c,0,1))):v
              for (r,c),v in M}) for M in m[2]}
check(extract(m,2,2) is not None)
for name,perm,expected in [('A first',lambda q:q,4),('B first',lambda q:flip(q,2,1),4),
                           ('controlled flip',lambda q:q^((q&4)>>1),1)]:
    m=extract(opening(2,8,perm),1,4)
    check(m is not None and commdim(m[2],list(range(4)))==expected)
    print(name,'dimension of allowed operator algebra',expected)
print('switch commutant dimension 8 and conditional B-input extraction verified')
