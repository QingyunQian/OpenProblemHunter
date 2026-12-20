if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from itertools import combinations
def power(p):
    return [v*v/sum(y*y for y in p)for v in p]
def audit(p):
    q=power(p)
    S=[i for i,v in enumerate(q)if v>p[i]]
    x=sum(p[i]for i in S)
    y=sum(q[i]for i in S)
    e=y-x
    g=0
    for _ in range(12):
        if x>F(1,2):x,y=1-x,1-y
        t=power([x,x,1-2*x])
        g=max(g,abs(y-t[0]),abs(y-t[1]))
        x,y=2*x,t[0]+t[1]
    assert e<=g*(2-F(1,2048))+F(1,4096)
    return e,g
cnt=0
for a,b in combinations(range(1,60),2):
    audit([F(a,60),F(b-a,60),F(60-b,60)])
    cnt+=1
print('tested ledgers',cnt)
print('power-rule TV and detected discrepancy',*audit([F(1,4),F(3,4)]))
p=F(1,3)
assert power([p,1-p])[0]==F(1,5)
assert power([p,p,p])[0]==p
print('same ticket, different prices',F(1,5),p)
