from math import exp,log,sqrt
u=log(1201)
def f(t): return 2*exp(1.5*t)
m=100000
v=sum(f((i+.5)*u/m) for i in range(m))*u/m
w=4*(1201**1.5-1)/3
if abs(v/w-1)>1e-8: raise ArithmeticError
d=w*1e-18/6e-11
if d*3*exp(1)>=.0076: raise ArithmeticError
print("integral %.6f factor %.10f bound %.10f required %.6f"%(w,d,d*3*exp(1),.01/d))

r=.5
s=.1
eps=.25
if .25+s>r*(1-s):raise ArithmeticError
c=(1-r*eps)/sqrt((1+r*r)*(1+eps**2))
L=sqrt(1+eps**2)
for j in range(-40,41):
    y=r*j/40
    for h in (-1,0,1):
        for fx in (1-s,1+s):
            for fy in (-.35,.35):
                if abs(fy)>r*fx or fx+y*fy<0:raise ArithmeticError
                proj=(1+eps*y*h)/sqrt((1+(eps*h)**2)*(1+y*y))
                if proj<c-1e-14:raise ArithmeticError
if d*L/c>=.01:raise ArithmeticError
print("invariant cone constants and shift cap",c,L,d*L/c)
