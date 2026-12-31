"""Test the general fractional-shift threshold using exact endpoint rows."""
from fractions import Fraction as F
from itertools import product
count=0
for g,k,D,b in product(map(F,[1,3,8,28]),map(F,[1,3,8,28]),
                        [F(s*j,11) for s in (-1,1) for j in (1,11,100,500)],
                        [F(i,10) for i in range(1,11)]):
    v=g*D/(g+k)
    t=D/k
    p=k/(g+k)
    def ray(u):
        z=v*u
        return g*k+(D-z)*z,g*(D-z)-k*z
    e=(1-b,1+b)
    M=max(1+t*t*p*u*(1-(1-p)*u) for u in e)
    bound=b*abs(t)/M
    assert M>=1
    if b==1:
        assert bound==abs(D)/(k+2*D*D*max(k-g,0)/(g+k)**2)
    u=max(e,key=lambda a:ray(a)[0])
    x,y=ray(u)
    assert x>0 and abs(y/x)==bound
    for a in (1-b,1+b,1-2*b,1+2*b,1+b/2,1-b/2,1-b-F(1,1000),1+b+F(1,1000)):
        x,y=ray(a)
        if x>0 and abs(y/x)<=bound:
            assert abs(a-1)<=b
    count+=1
print('fractional threshold cases',count)
