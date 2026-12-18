from math import pi,atan,tan,sqrt,sin,cos
# integral of (1-cos z)/z^2, with analytic mean tail
m=200000
L=200
h=L/m
v=sum(2*(sin((i+.5)*h/2)/((i+.5)*h))**2 for i in range(m))*h+1/L
if abs(v-pi/2)>3e-5: raise ArithmeticError
print("Levy integral %.8f"%v)
for s in [1,sqrt(3),.1,10]:
    theta=.5-atan(1/s)/pi
    if abs(s/tan(pi*theta)-1)>1e-12: raise ArithmeticError
    print("scale %.7f exponent %.9f"%(s,theta))
