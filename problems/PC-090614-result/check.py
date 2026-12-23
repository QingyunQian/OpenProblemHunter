def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import permutations,product
from math import sin,cos
for a,b,c in product([.2,1.1,-2.4,0,3],repeat=3):
    u=cos(a)+cos(b)-cos(c)-cos(a+b-c)
    v=4*cos((a+b)/2)*sin((c-b)/2)*sin((c-a)/2)
    check(abs(u-v)<1e-12)
def comp(p,q,start,omit):
    seen={start}
    while True:
        nxt=seen|{v for m in (p,q) for i,j in enumerate(m) if omit not in (i,j) and (i in seen or j in seen) for v in (i,j)}
        if nxt==seen:return seen
        seen=nxt
count=0
for n in range(2,6):
    for p,q in product(permutations(range(n)),repeat=2):
        if p[0]*q[0]==0 or len(comp(p,q,0,-1))<n:continue
        z=comp(p,q,p[0],0)
        if len(z)<n-1:
            check(p.index(0) in z and not ({q[0],q.index(0)}&z))
            count+=1
check(count>0)
print('125 phase tests and',count,'articulation cancellations passed')
