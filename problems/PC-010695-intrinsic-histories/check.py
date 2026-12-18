from fractions import Fraction as F
from itertools import product
def require(b):
    if not b: raise ArithmeticError()
for m in [6,12,18,30]:
    for r in [3,7,31]:
        for j,t in product(range(m),range(m+1)):
            reads=[(j+t)%m]*r
            require(all((a-t)%m==j for a in reads))
    for k in range(m+1):
        x=[int(j<k) for j in range(m)]
        p=F(k,m)
        # V x has constant real and centered imaginary components.
        v=[(p,y-p) for y in x]
        require(sum(a*a+b*b for a,b in v)/m==p)
        require(sum(y*b for y,(a,b) in zip(x,v))/m==p-p*p)
        cross=sum(y*(2*p-y) for y in x)/m
        if k==m//3: require(cross==F(-1,9))
print('Four clock sizes and three record multiplicities. Balanced imaginary and negative real overlaps passed')

# Non-stationary witness in H = diag(0, 1, 2) with K = span{e0, e1}, P = |e0><e0| + |e1><e1|
# Initial psi = (e0 + e1)/sqrt(2); at t = pi/2, e^{-i H t} gives (1, -i, 0)/sqrt(2)
psi_t = (complex(1, 0) / (2 ** 0.5), complex(0, -1) / (2 ** 0.5), complex(0, 0))
# Event |e0><e0| yields branch vector b = (1/sqrt(2), 0, 0) in K
b = (psi_t[0], complex(0, 0), complex(0, 0))
comp = tuple(x - y for x, y in zip(psi_t, b))
Vb = (b[0], b[1], complex(0, 1) * b[2])  # V = P + i(I - P)
ov_comp = sum(x.conjugate() * y for x, y in zip(b, comp))
ov_Vb = sum(x.conjugate() * y for x, y in zip(b, Vb))
leak = abs(b[2]) ** 2
require(abs(sum(abs(z) ** 2 for z in b) - 0.5) < 1e-12)
require(abs(ov_comp) < 1e-12 and leak == 0.0)
require(abs(ov_Vb - 0.5) < 1e-12 and abs(ov_Vb.imag) < 1e-12)
print('Non-stationary 3-level witness passed: p=1/2, eta=0, ||(I-P)b||^2=0, <b,Vb>=1/2 (real)')
