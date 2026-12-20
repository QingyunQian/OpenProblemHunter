if not __debug__:
    raise SystemExit("Enable assertions")
"""Finite analogues of the transfer, entropy and scale identities."""
from itertools import product
from math import exp, log
from fractions import Fraction as F
def entropy(p):
    return -sum(t*log(t)for t in p if t>0)
def test(L,wall):
    # N particles on N sites. A finite diagonal regularizes coincidences.
    W=range(L)
    def v(i,j):
        t=abs(i-j)
        return 1/(1+(t if wall else min(t,L-t)))
    b=[sum(v(i,j) for j in W)for i in W]
    def H(x):
        return sum(v(i,j)for k,i in enumerate(x) for j in x[k+1:])-sum(b[i]for i in x)+sum(b)/2
    X=list(product(W,repeat=L))
    h={x:H(x)for x in X}
    z=sum(exp(-h[x])for x in X)
    p={x:exp(-h[x])/z for x in X}
    ent=entropy(p.values())
    eh=sum(p[x]*h[x]for x in X)
    rhs=-2*eh/L-sum(p[x]*sum(b[i]for i in x)for x in X)/L**2
    delta=kl=cost=0.
    for u in W:
        q=dict.fromkeys(X,0.)
        for x in X:
            for j in W:
                y=x[:j]+(u,)+x[j+1:]
                q[y]+=p[x]/L
        cost+=(ent-entropy(q.values()))/L
        delta+=sum((q[x]-p[x])*h[x]for x in X)/L
        kl+=sum(q[x]*log(q[x]/p[x])for x in X if q[x])/L
    assert abs(rhs-delta)<2.e-11
    assert abs(kl-cost-delta)<2.e-11
    assert cost<=log(2)+1.e-10
    assert kl>=-1.e-10
    print(L,'walls' if wall else 'periodic','entropy %.6f energy %.6f KL %.6f'%(cost,delta,kl))
for L in (3,4,5):
    for boundary in (True,False):test(L,boundary)
# Test L1 derivative overlap rates on all dyadic pairs through 20.
for d in (1,2,3,7):
    for n in (2,5,10,20):
        a=[2**k for k in range(n)]
        total=sum(min(F(i,j),F(j,i)**d) for i in a for j in a)
        assert total<=3*n
print('16 multiscale overlap tests')
for s in [F(-199,100),F(-3,2),F(-1),F(-1,100)]:
    # t_R = epsilon R^(-s-1). Both error powers coincide.
    assert -1-(-s-1)==-s-2-2*(-s-1)==s<0
print('negative exponent tests passed')
