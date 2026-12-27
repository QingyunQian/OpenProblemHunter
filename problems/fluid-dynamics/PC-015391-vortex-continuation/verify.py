"""Exact kernel and diagonal-cutoff algebra, with 2*pi removed."""
from fractions import Fraction as F
from itertools import product

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))
def Q(x):
    return x[1]+1,x[0]-1
def K(x,y):
    a,b=sub(x,y)
    return F(-b,a*a+b*b), F(a,a*a+b*b)
def H(x,y,grad):
    return dot(K(x,y),sub(grad(x),grad(y)))/2
def grad(x):
    a,b=x
    return (3*a*a+b, a+4*b**3)
def pullback(x):
    a,b=grad(Q(x))
    return b,a

pts=list(product(range(-2,3),repeat=2))
pairs=0
for x,y in product(pts,repeat=2):
    if x==y:
        continue
    assert H(x,y,grad)==H(y,x,grad)
    assert H(x,y,lambda p:p)==0
    assert H(Q(x),Q(y),grad)==-H(x,y,pullback)
    pairs+=1
w=[F(i+1,325) for i in range(len(pts))]
assert sum(w)==1
left=right=F()
for i,x in enumerate(pts):
    for j,y in enumerate(pts):
        if x!=y:
            left+=w[i]*w[j]*dot(K(x,y),grad(x))
            right+=w[i]*w[j]*H(x,y,grad)
assert left==right
print("PASS:",pairs,"ordered pairs, reflection and inertia identities, cloud symmetrization =",left)
