from fractions import Fraction as F
p=F(9,10); a=F(1,10); m=F(11,10)
assert p*m+(1-p)*a==1
assert p*(m-1)**2+(1-p)*(a-1)**2==F(9,100)
cosmic=F(55,100)*p/(p+2*(1-p))
assert cosmic==F(45,100)
print("sharp cosmic lower bound",cosmic)
for l,r,v in [(1,1,F(1,2)),(2,3,F(2)),(4,3,F(4))]:
    p=4*(l*r-v)/(l+r)**2
    q=F(l,l+r)-p/2
    assert min(p,q,1-p-q)>=0
    assert (l+r)**2*(p/4+q)-l*l==v
    print("midpoint branch",p)
