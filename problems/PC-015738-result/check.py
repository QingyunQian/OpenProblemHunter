def check(value):
    if not value: raise ArithmeticError("test failed")

# Exact CSS audit on a small two-type instance, including wire spacers.
from itertools import product
def bit(i): return 1<<i
def odd(x): return x.bit_count()%2
def span(rows):
    S={0}
    for r in rows:S|={s^r for s in S}
    return S
def dual(rows,x):return all(not odd(x&r) for r in rows)
# [[4,2,2]] with X and Z check 1111 on the same data.
# One empty path vertex inside each check.
def split(offset):
    parts=[1,2,0,4,8]
    pieces=[]
    links=[bit(offset+j) for j in range(4)]
    for j,d in enumerate(parts):
        pieces.append(d^(links[j-1] if j else 0)^(links[j] if j<4 else 0))
    return pieces,links
x,xlink=split(4)
z,zlink=split(8)
F=x+zlink
Z=z+xlink
def pi(s,links):
    y=s&15
    for a,b in zip(links,[1,3,3,7]):
        if s&a:y^=b
    return y
SX={s for s in span(F) if dual(Z,s)}
SZ={s for s in span(Z) if dual(F,s)}
check(len(SX)==len(SZ)==2)
check(len(span(F))==len(span(Z))==512)
for links,checks,center in [(xlink,F,SZ),(zlink,Z,SX)]:
    S=span(checks)
    small=[]
    for v in range(4096):
        check((v in S)==(pi(v,links) in (0,15)))
        check(dual(center,v)==(odd(pi(v,links))==0))
        if dual(center,v) and v not in S:small.append(v.bit_count())
    check(min(small)==1 and pi(links[1],links)==3)
    check(min(small)*4>=2)
print("projected syndromes, kernels, dressed distances passed")
pairs=[]
for f in F:
    anti=[z for z in Z if odd(z&f)]
    check(len(anti)>=2)
    a,b=anti[:2]
    check(odd(f&(a^b))==0)
    pairs.append((f,a,b))
B=max(sum(z in (a,b) for f,a,b in pairs) for z in Z)
# Check the diagonal dominance certificate for all basis vectors.
# The shifted Hamiltonian is multiplied by 2B.
for v in range(4096):
    d=sum(odd(z&v) for z in Z)
    off=sum(2*odd(v&(a^b)) for f,a,b in pairs)
    check(4*B*d-off>=2*B*d)
    check(d>=int(not dual(SZ,v)))
print("all 4096 rows checked, load",B)
