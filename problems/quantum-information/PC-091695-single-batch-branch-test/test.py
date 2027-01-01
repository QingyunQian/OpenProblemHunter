from fractions import Fraction as F
from math import comb
b=F(1,99)
print("upper constant odd numerator",float(sum(comb(15,k)*b**(k-3) for k in range(3,16))))
print("upper constant acceptance derivative",float(sum(comb(14,k-1)*b**(k-3) for k in range(3,16))))
print("upper constant acceptance times log derivative",float(sum(k*comb(15,k)*b**(k-3) for k in range(3,16))))
a=[0]*16
for x in range(32768):
    t=0
    for i in range(15):
        if (x>>i)&1:t^=i+1
    if t==0:a[bin(x).count("1")]+=1
print(a)
for r in [1,2,100,10000]:
    m=F(1,100*r)
    w=[cnt*b**k*((15-k)+k*m/(1-m)/b)/15 for k,cnt in enumerate(a)]
    p=sum(w[1::2])/sum(w)
    x,y=1-2*m,F(49,50)
    assert p==(1-(x*y**14+7*x*y**6+8*y**7)/(1+7*y**8+8*x*y**7))/2
    print(r, float(p/m))
assert F(1,2**48*15)>1024*F(1,2**64-1)
