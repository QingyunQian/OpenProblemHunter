"""Independent check using rational half-angle bounds for arccos."""
from fractions import Fraction as Q
from itertools import combinations,product
def cut_bound():
    edges=[(a,b) for a,b in combinations(range(6),2) if a//3!=b//3]
    count=0
    for x in product((0,1),repeat=6):
        base=[(i,j)for i,j in edges if x[i]!=x[j]]
        for f in product((0,1),repeat=6):
            if any(not f[i] and not f[j] for i,j in base):
                continue
            y=[a^b for a,b in zip(x,f)]
            assert sum(y[i]!=y[j] for i,j in edges)<=3*sum(f)-len(base)
            count+=1
    print('Switch tests on K3,3:',count)

# For theta in [0,1] use cos(theta)<=1-theta^2/2+theta^4/24.
p=Q('3.14159')
rho=Q('0.942808')
assert 9*rho*rho<8
a,b=Q('0.07631'),Q('0.13088')
for t,r in [(a,rho),(b,Q(5,6))]:
    x=t*p
    assert 0<x<1 and 1-x*x/2+x**4/24<(1+r)/2
z=(1-rho)/(1+rho*rho)/p
w=3*(2*a+2*b+z)
assert w<Q('1.275') and Q('9.2')*w<Q('8.54')*(w+Q('.1'))
print('Arithmetic passed.')
cut_bound()
