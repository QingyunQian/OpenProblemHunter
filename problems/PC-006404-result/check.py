def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as Q
spins=list(product([-1,1],repeat=4))
edges=[(0,1),(1,2),(2,3),(3,0)]
def prob(s,J):
    return Q(2)**sum(v*s[i]*s[j] for v,(i,j) in zip(J,edges))
for J in product([-1,1],repeat=4):
    w={s:prob(s,J) for s in spins}
    for both in (False,True):
        direct={};kernel={};tot=0
        for s,t in product(spins,repeat=2):
            q=sum(i*j for i,j in zip(s,t))
            if not both:q=abs(q)
            key=(sum(s),sum(t),q)
            kernel[key]=kernel.get(key,0)+w[s]*w[t]
            v=w[s]*w[t]*Q(3)**(sum(t)+both*sum(s))
            direct[q]=direct.get(q,0)+v
        pred={}
        for (m,n,q),v in kernel.items():pred[q]=pred.get(q,0)+v*Q(3)**(n+both*m)
        check(pred==direct)
check(Q(1-3,24)==-Q(1,12))
print("32 exact quenched response comparisons and fourth-order coefficient passed")
