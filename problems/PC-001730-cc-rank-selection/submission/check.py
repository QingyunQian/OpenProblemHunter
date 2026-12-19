"""Exact CC iteration test on the invariant pair subspace of a fermion model."""
from fractions import Fraction as Q
from math import factorial

# Four blocks, each occupied pair can move to a virtual pair via a two-body
# fermionic hop. Density interactions couple consecutive virtual pairs.
# L=16, gap 1 per electron. Other occupations are invariantly excluded
# from the ground branch, which starts from the reference at zero coupling.
L=16
n=4
states=range(1<<n)
b=Q(1,65536)
B=(2*n+n-1)*b
assert B<=Q(1,256*L)
def rank(s): return 2*s.bit_count()
def perturb(x):
    return [b*(sum(x[s^(1<<j)] for j in range(n))+
               (s&(s>>1)).bit_count()*x[s]) for s in states]
def action(t,x):
    return [sum(t[u]*x[s^u] for u in t if (u&s)==u) for s in states]
def exponential(t,x,sign):
    y=list(x)
    for j in range(1,n+1):
        x=action(t,x)
        y=[a+Q(sign**j,factorial(j))*v for a,v in zip(y,x)]
    return y
def residual(t):
    right=exponential(t,[Q(int(s==0)) for s in states],1)
    return exponential(t,perturb(right),-1)
def step(t,k):
    r=residual(t)
    return {s:-r[s]/rank(s) for s in states if 0<rank(s)<=k}
def energy(t):return residual(t)[0]

def below_ground(x):
    # exact positive definiteness of H-xI via Schur complements
    a=[[b if (i^j).bit_count()==1 else Q(0) for j in states] for i in states]
    for i in states:a[i][i]=rank(i)+b*(i&(i>>1)).bit_count()-x
    for i in states:
        if a[i][i]<=0:return False
        for j in range(i+1,len(a)):
            scale=a[j][i]/a[i][i]
            for k in range(i+1,len(a)):a[j][k]-=scale*a[i][k]
    return True
t={k:{} for k in (2,4,8)}
for m in range(1,6):
    t={k:step(v,k) for k,v in t.items()}
    e={k:energy(v) for k,v in t.items()}
    for k in t:
        assert sum(map(abs,t[k].values()))<1
        if k>=2*m or k==8:assert e[k]==e[8]
        for s,w in t[k].items():
            if rank(s)<=k-2*(m-1):assert t[8][s]==w
    if m==2:assert any(t[4][s] for s in t[4] if rank(s)==4)
    if m==3:assert e[2]!=e[8]
    err=3*B/L**m
    assert below_ground(e[8]-err) and not below_ground(e[8]+err)
    print("m",m,"full energy %.12g"%float(e[8]),"FCI bracket radius",err,
          "rank-2 difference %.5g"%float(abs(e[2]-e[8])))
print("PASS: rational rank comparisons and exact FCI brackets")
