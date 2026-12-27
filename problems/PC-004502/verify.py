"""Small noncommuting instance testing the projected recurrence. NumPy."""
import itertools
import numpy as np

n=7
d=1<<n
v=np.arange(d)
h=np.diag(np.array([int(x).bit_count() for x in v],float))
terms=[]
for i in range(n):
    for mask,c in [(1<<i,.003),((1<<i)|(1<<((i+1)%n)),-.002)]:
        terms.append((mask,abs(c)))
        h[v,v^mask]+=c*(-1)**i
e,u=np.linalg.eigh(h)
e-=e[0]
checks=0
probs={}
for mask in range(1<<n):
    s=(v&mask)==mask
    probs[mask]=np.linalg.norm(u[s],axis=0)
for mask in range(1,d):
    m=mask.bit_count()
    region=(v&mask)==mask
    assert np.linalg.eigvalsh(h[region][:,region])[0]>=m/2
    sel=e<=m/4
    rhs=sum(2*c*probs[mask&~t] for t,c in terms if t&mask)
    if np.max((m*probs[mask]/4-rhs)[sel])>1e-12:
        raise ArithmeticError(mask)
    checks+=int(sel.sum())
print("projected costs",d-1,"eigenstate inequalities",checks)
