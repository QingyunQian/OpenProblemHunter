from itertools import product
from fractions import Fraction as F
def require(b):
    if not b: raise ArithmeticError()
bits=(0,1)
pairs=list(product(bits,repeat=2))
def encode(p):
    return {(s,t,a,b): (int(a==b)*p[0][a],p[0][a]/2,p[0][b]/2,p[1][a^b]/2)[2*s+t]
        for s,t in pairs for a,b in pairs}
for u,v in pairs:
    p=[[F(1-u),F(u)],[F(1-v),F(v)]]
    E=encode(p)
    for s,t in pairs:
        for a in bits:
            require(sum(E[s,t,a,b] for b in bits)==(F(1,2) if s else p[0][a]))
            require(sum(E[s,t,b,a] for b in bits)==(F(1,2) if t else p[0][a]))
    for a in bits: require(sum(E[1,1,b,b^a] for b in bits)==p[1][a])
words=list(product(bits,repeat=4))
loss=lambda w: sum((w[x]^w[2+y])!=x*y for x,y in pairs)
good=[w for w in words if loss(w)==1]
require(len(good)==8 and min(map(loss,words))==1)
for x,y in pairs:
    for a,b in pairs:
        require(sum(w[x]==a and w[2+y]==b for w in good)==(3 if a^b==x*y else 1))
# Exhaust the side-filter test for three transcript atoms and integer masses 0,1,2.
data=list(product([(a,s) for s in range(3) for a in range(s+1)],repeat=3))
for p,q in product(data,repeat=2):
    def diff(t):
        def dot(z,i): return sum(b*z[j][i] for j,b in enumerate(t))
        return dot(p,0)*dot(q,1)-dot(q,0)*dot(p,1)
    if all(not diff(t) for t in product(bits,repeat=3) if sum(t)<=2):
        require(all(not diff(t) for t in product(range(3),repeat=3)))
print('4 gbit vertices, 16 assignments, 8 single-loss words and',len(data)**2,'transcript pairs passed')
