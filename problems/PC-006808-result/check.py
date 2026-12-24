def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cos,sqrt
from itertools import product
g=[1,1,-1,-1]
F=[]
for a,b in ((1,0),(0,1),(1,1),(1,-1)):
    for t in range(2):
        F.append([g[(a*x+b*y+t)%4] for x,y in product(range(4),repeat=2)])
for i,f in enumerate(F):
    check(sum(f)==0)
    for j,h in enumerate(F):check(sum(x*y for x,y in zip(f,h))==16*(i==j))
for n in [1,2,8,24,48,96]:
    c=cos(.2)**(2*n)
    w=(1+cos(.4)**n+6*c)/8
    e=c*c/(2*(w+sqrt(max(0,w*w-c*c))))
    check(abs(w-c)<1e-14 if n==1 else 0<e<c/2)
    if n==24:check(c/2<.2)
    print(n,'image .500000 diffraction %.6f joint %.6f'%(c/2,e))
