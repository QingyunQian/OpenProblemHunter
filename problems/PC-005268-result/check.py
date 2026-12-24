def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi, cos, sin, sqrt
from itertools import product
def h(x,y,z,a): return (cos(z)-a*cos(y))*cos(2*x)*cos(3*y)
def sinc(x): return sin(x)/x
for a in [.25,.5,.75]:
    avg=sinc(.2)*(sinc(pi/3)*sinc(.3)-a*(sinc(.2)+sinc(.4))/2)
    check(avg>0)
    check(h(0,0,0,a)>0 and ((h(0,0,1,a)<0)==(a>.5)))
    checks=0
    for i,k,l,m in product(range(4),range(2),range(2),range(2)):
        if k!=l: continue
        u=((-1)**(k+m),(-1)**i,(-1)**(k+3*m))
        for signs in product([1,-1],repeat=3):
            x,y,z=(.047,.081,.901)
            X,Y,Z=(signs[0]*x+i*pi/2,signs[1]*y+k*pi,signs[2]*z+l*pi)
            t=.391
            def wave(x,y,z,t):return ((cos(z)-a*cos(y))*cos(t),cos(2*x)*cos(2*t),cos(3*y)*cos(3*t))
            check(max(abs(v-w*s) for v,w,s in zip(wave(x,y,z,t),wave(X,Y,Z,pi*m-t),u))<1e-12)
            checks+=1
    print(a,'box mean %.10f'%avg,'operations',checks)
