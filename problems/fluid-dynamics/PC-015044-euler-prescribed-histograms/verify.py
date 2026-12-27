"""Rational checks for the phase obstruction and histogram interpolation."""
from fractions import Fraction as F
from itertools import product

a = (-4,-1,2,7)
m = (2,5,3,6)
count=0
for vals in product(range(-2,3),repeat=3):
    b=vals+(-sum(vals),)  # integrated perturbations on the phases
    B=[sum(b[j+1:]) for j in range(3)]
    lhs=sum(x*y for x,y in zip(a,b))
    assert lhs==sum((a[j+1]-a[j])*B[j] for j in range(3))
    if min(B)>=0:
        assert lhs>=0 and ((lhs==0)==(max(map(abs,b))==0))
    count+=1

atoms=[F(-1,2),F(1,4)]
law=[F(1,3),F(2,3)]
var=sum(x*x*p for x,p in zip(atoms,law))
assert sum(x*p for x,p in zip(atoms,law))==0
weights=[F(2,5),F(3,5)]
bias=[F(3),F(-2)]
alpha=F(1,8)
for j in range(51):
    t=F(j,50)
    cells=[]
    for b in bias:
        p=[q*(1+(1-2*t)*alpha*b*x) for q,x in zip(law,atoms)]
        assert min(p)>0 and sum(p)==1
        assert sum(x*q for x,q in zip(atoms,p))==(1-2*t)*alpha*b*var
        cells.append(p)
    assert [sum(w*p[k] for w,p in zip(weights,cells)) for k in range(2)]==law
print("PASS:",count,"tail-sum tests and 51 exact histogram interpolants, variance",var)
