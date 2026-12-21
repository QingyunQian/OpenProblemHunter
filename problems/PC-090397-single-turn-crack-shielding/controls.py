from exclusion import *
n,j,B=next(leaves())
X,L,U=walls(B,64)
z=Fraction(253,128)
i=next(i for i in range(len(X)-1) if X[i]<=z<=X[i+1])
v=L[i]+(L[i+1]-L[i])*(z-X[i])/(X[i+1]-X[i])
assert v==Fraction(1000,1024)>Fraction(999,1024) and U[0]==L[0]==0
assert Fraction(6,10)**2+Fraction(39,100)**2>Fraction(1,2)
assert 2+(I(1)/4+I(4)/64)/(1-I(1)/256)<I('2.4')
assert I('.06212')*2/iv.pi>I('.039') and I('2.4')*iv.pi/200<I('.039')
print('First-box lower wall',v,'physical offsets',L[0],U[0])
from collections import Counter
print('Tree split counts',Counter(a for a,*_ in leaves()),Counter(a for a,*_ in refined()))
