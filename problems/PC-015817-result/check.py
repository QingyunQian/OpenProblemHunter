def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb
# Gram entries of the centered labels plus common parent
for K in (4,16,64,1024):
    def inner(i,j): return int(i==j)-F(1,K)+F(1,K)
    check(inner(0,0)==1 and inner(0,1)==0)
    check(sum(int(i==0)-F(1,K) for i in range(K))==0)
    loss2=2*(1-(1-F(1,K)))
    print(K,"squared distance",loss2)
eps=F(1,10)
K=1024
check(8<K*eps**2)
for n in (200,400,800,1600):
    steps=n//64
    m=K**(steps-1)
    # Reserve m+1 words per child. A distance floor n/12.
    d=n//12
    V=sum(comb(n,j) for j in range(d))
    check(m*K*(m+1)*V<2**n)
    # Use a separate fixed prefix for each child, coding in the suffix.
    length=n-steps*10
    Vtail=sum(comb(length,j) for j in range(d))
    check(m*K*(m+1)*Vtail<2**length)
    print(n,steps,"log2 children at last level",steps*10,"gap >=", (d+1)//2-1)
