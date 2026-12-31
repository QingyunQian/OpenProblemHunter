"""Finite checks of the speed ratio and the spectral-carrier argument."""
from fractions import Fraction as F
import sympy as s
from itertools import combinations
u=s.symbols('u', real=True)
a,b,c,A,B,C=s.symbols('a b c A B C')
R=a+2*b*u+c*u**2
S=A+2*B*u+C*u**2
W=s.expand((s.diff(R,u)*S-R*s.diff(S,u))/2)
assert W==s.expand((b*A-a*B)+(c*A-a*C)*u+(c*B-b*C)*u**2)
print('projective derivative / 2:',W)
metrics=[(F(i,j),F(k,4), (1+F(k,4)**2)/F(i,j))
         for i,j in [(1,1),(1,2),(2,1),(2,3),(3,2)] for k in range(-4,5)]
for v,w in combinations(metrics,2):
    assert v[0]*v[2]-v[1]**2==w[0]*w[2]-w[1]**2==1
    assert any(v[i]*w[j]!=v[j]*w[i] for i,j in combinations(range(3),2))
print('distinct determinant-one pairs:',len(list(combinations(metrics,2))))
# A rotation transversal is a two-interval model. For each tested arc
# induce twice and check the return tower counting bound on a finite cycle.
def towers(steps, subset):
    q=len(steps)
    cnt={}
    for a in subset:
        b=a
        for t in range(1,q+1):
            b=steps[b]
            if b in subset:
                cnt.setdefault(t,[]).append(a)
                break
    assert sum(t*len(l) for t,l in cnt.items())==q
    return cnt
for q,d in [(89,55),(233,144),(610,377),(1597,987)]:
    step=[(x+d)%q for x in range(q)]
    for length in (5,13,21,34):
        cells=towers(step,set(range(length)))
        assert len(cells)<=3
        t=max(cells,key=lambda z:z*len(cells[z]))
        j=cells[t]
        assert len(j)==max(j)-min(j)+1
        inner=towers(step,set(j))
        assert len(inner)<=3
        assert 9*t*max(len(l) for l in inner.values())>=q
print('nested transversal tower tests PASS (illustration only)')
