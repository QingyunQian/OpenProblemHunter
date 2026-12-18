from itertools import permutations, product
from fractions import Fraction as F
def require(x):
    if not x: raise ArithmeticError()
p=[0,0,1,1]
cross=[(i,j) for i,j in product(range(4),repeat=2) if p[i]!=p[j]]
rows=[[int(perm[j]==i) for i,j in cross] for perm in permutations(range(4))]
good=[]
for w in product((-1,0,1),repeat=len(cross)):
    if all(sum(x*y for x,y in zip(w,r))==0 for r in rows): good.append(w)
require(set(good)=={tuple(t*(p[i]-p[j]) for i,j in cross) for t in (-1,0,1)})
for shift in range(-5,6):
    for chi in range(-3,4):
        # Compose a shift with a finite orthogonal rotation on the drain.
        score=F(0)
        for j in range(-20,21):
            i=j+shift
            out={i:F(1)}
            if i in (-2,3): out={i:F(9,25),1-i:F(16,25)}
            for k,mass in out.items(): score+=mass*((k>=chi)-(j>=chi))
        require(score==shift)
print('6561 counters, 24 permutations, 77 rotated shift/cut cases passed')
