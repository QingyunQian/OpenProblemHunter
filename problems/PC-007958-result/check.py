def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
L=100;s=10
for T in [200,1000,10000]:
    X=(-T,-T);Y=(T,L+T);A=(0,0);B=(s,L+s);C=(s,0)
    def interval(p,q):return (p[0]-q[0])**2-(p[1]-q[1])**2
    check(interval(A,X)==interval(B,Y)==0)
    check(all(interval(p,Y)<0 for p in [A,C,X]))
    for t,u in product([-T-.2,-T+.2],[51,99,200]):
        check(interval(X,(t,t+u))<0)
print("null pairings and spacelike input geometry at three scales")
