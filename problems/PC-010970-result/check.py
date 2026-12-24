def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations, product
def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")

edges=[(0,3),(0,8),(1,2),(1,6),(2,7),(2,8),
       (3,4),(4,7),(5,6),(5,8),(7,9),(8,9)]
N=10
full=2**N-1
adj=[0]*N
for a,b in edges:
    adj[a]|=1<<b
    adj[b]|=1<<a
def support(g):
    z=0
    for j in range(N):
        if (g>>j)&1:
            z^=adj[j]
    return g|z

hits=[0]*(full+1)
for g in range(full+1):
    hits[support(g)]+=1
for j in range(N):
    for a in range(full+1):
        if (a>>j)&1:
            hits[a]+=hits[a^(1<<j)]
def cut(a):
    # Second entropy computation via binary cut rank.
    basis={}
    for i in range(N):
        if a>>i&1:
            r=adj[i]&~a
            while r:
                j=r.bit_length()
                if j not in basis:
                    basis[j]=r
                    break
                r^=basis[j]
    return len(basis)
s=[cut(a) for a in range(full+1)]
for a,t in enumerate(s):
    check(t==s[full^a] and hits[a]==1<<(a.bit_count()-t))
print("all 1024 cut ranks agree with stabilizer counts")

def rep(a):
    return min(a,a^full)
def constraints():
    # Enumerate all unordered nonempty disjoint pairs exactly once.
    for a in range(1,full):
        b=full^a
        while b>a:
            yield a,b
            b=(b-1)&~a
def add_independent(piv,a,b,p):
    row={}
    for j,v in ((rep(a),1),(rep(b),1),(rep(a|b),-1)):
        if j:row[j]=(row.get(j,0)+v)%p
    while row:
        k=max(row)
        c=row[k]
        if k not in piv:
            piv[k]={j:(v*pow(c,-1,p))%p for j,v in row.items()}
            return True
        for j,v in piv[k].items():
            w=(row.get(j,0)-c*v)%p
            if w:row[j]=w
            elif j in row:del row[j]
    return False

piv={}
count=0
active=0
cert=[]
for x,y in constraints():
    count+=1
    gap=s[x]+s[y]-s[x|y]
    check(gap>=0)
    if gap==0:
        active+=1
        if add_independent(piv,x,y,3):
            cert.append((x,y))
check(count==(3**N-2*2**N+1)//2)
print("inequalities",count,"tight",active,"rank mod 3",len(piv))
print("free coordinates",sorted(set(range(1,512))-set(piv)))
check(len(piv)==510)

groups=dict(A=6,B=24,C=96,D=128,E=256,F=513)
check(sum(groups.values())==full)
check(all(not (x&y) for x,y in combinations(groups.values(),2)))
def S(word):
    return s[sum(groups[c] for c in word)]
lhs=['BD','CE','ABC','ABE','ACD','ACD','BCDE']
rhs=['AB','AB','AC','BE','CD','ABCD']
left=list(map(S,lhs))
right=list(map(S,rhs))
print("left",left,sum(left))
print("right",right,sum(right))
check(sum(left)-sum(right)==-1)
print("hypergraph inequality value -1 bit")

from pathlib import Path
requirement=Path(__file__).with_name('basis.tsv')
if requirement.exists():
    check(cert==[tuple(map(int,line.split())) for line in requirement.read_text().splitlines()])
    print("510 selected pairs agree with basis.tsv")
