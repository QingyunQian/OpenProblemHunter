if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
p=[F(x,7) for x in [3,2,2]]
r=[1,2,4]
for i in range(3):
    assert 2*r[i]*p[i]-r[i]*p[(i+1)%3]==F(4,7)
def marked(x):
    return [2*r[i]*x[(i+1)%3]-r[i-1]*x[i-1] for i in range(3)]
mean=lambda x:sum(a*b for a,b in zip(p,x))
drift=marked([1]*3)
q=mean(marked(drift))-mean(drift)**2
assert q!=0 and mean(drift)==F(12,7)
# Sum the incidence columns over the hidden loop.
assert [sum(int((i+1)%3==j)-int(i==j) for i in range(3)) for j in range(3)]==[0,0,0]
print('mean, second variance coefficient',mean(drift),q)
