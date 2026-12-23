def check(value):
    if not value: raise ArithmeticError("test failed")

import math, cmath
def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e
for m in (2,3,4,7,16,83,1000):
    g=math.pi/(2*m)
    u=math.asin(math.sqrt(math.sin(g)))
    v=math.atan(math.tan(u)*math.cos(u))
    q=(1,0,0,0)
    for j,t in [(2,-v/2),(1,u/2),(2,u),(1,-u/2),(2,-v/2)]:
        p=[math.cos(t),0,0,0]
        p[j]=math.sin(t)
        q=mul(q,p)
    check(max(abs(x-y) for x,y in zip(q,(math.cos(g),0,0,math.sin(g))))<1e-13)
for r in range(3,31):
    mask=1
    for i in range(1,r-1):
        pair=3<<(i-1)
        check((mask&pair).bit_count()==1)
        mask^=pair
        check(mask==1<<i)
print("7 quaternion loop identities and 28 moving-check paths passed")
