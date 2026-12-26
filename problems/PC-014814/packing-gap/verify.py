"""Exact checks for the four-block proof. Python 3 standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product

def check(ok):
    if not ok:
        raise ArithmeticError("check failed")

def falling(n,k):
    t=1
    for i in range(k):
        t*=n-i
    return t

def bound(d,m):
    return 1/(196*m*m*d+F(24,d+1))

for d in range(5,1001):
    p=d//2
    v=F(4*falling(p,2)*falling(d-p,2),falling(d,4))
    check(v>=F(1,4))
    if d<15:
        s=list(combinations(range(d),p))
        check(v==F(sum(((0 in b)!=(2 in b)) and ((1 in b)!=(3 in b)) for b in s),len(s)))
    for m in [4,5]:
        check(bound(d,m)*70000000000*d>10**7)

def diff(A,B,u):
    a,ap=A[:u],B[:u]
    M=ap+A[u:]
    yield A,M,u
    yield M,B,len(B)-u

def add(c,a,b,r):
    check(not (set(a)&set(b)))
    c[tuple(sorted(a)),tuple(sorted(b))]+=r

def rect(c,A,C,B,D,q):
    a=set(A)-set(C)
    ap=set(C)-set(A)
    b=set(B)-set(D)
    bp=set(D)-set(B)
    U=set(A)&set(C)
    V=set(B)&set(D)
    check(len(a)+len(b)<=q and len(a)==len(ap) and len(b)==len(bp))
    H=set(range(4*q))-set(A+C+B+D)
    H=set(sorted(H)[:q-len(a)-len(b)])
    for i,j in product([0,1],repeat=2):
        S=H|[a,ap][i]|[b,bp][j]
        T=V|[bp,b][j]
        R=U|[ap,a][i]
        check(len(S)==len(T)==len(R)==q and len(S|T|R)==3*q)
        add(c,[A,C][i],[B,D][j],(-1)**(i+j))

for q in range(2,90):
    a,b,c,d=[list(range(i*q,(i+1)*q)) for i in range(4)]
    got=Counter()
    count=0
    for A,C,u in diff(a,c,q//2):
        for B,D,v in diff(b,d,q//2):
            if u+v<=q:
                rect(got,A,C,B,D,q)
                count+=1
            else:
                # Common base is fixed. Split only the last exchange.
                M=A[:q//2]+C[q//2:-1]+A[-1:]
                rect(got,A,M,B,D,q)
                rect(got,M,C,B,D,q)
                count+=2
    expected=Counter()
    for i,j in product([0,1],repeat=2):
        add(expected,[a,c][i],[b,d][j],(-1)**(i+j))
    check({k:v for k,v in got.items() if v}==dict(expected))
    check(count==4+q%2)
print("balanced sign count and bound verified for d = 5..1000")
print("formal product telescoping, disjoint supports and three-block partitions passed for q = 2..89")
for d in (5,8,21):
    print("d",d,"even q",bound(d,4),"odd q",bound(d,5))
