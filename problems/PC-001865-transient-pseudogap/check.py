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

from math import log,exp,sqrt
for y in (1,10,100,1000,10000,100000):
    finite=sum(exp(-j*log(2)-y/(10*j)) for j in range(1,801))
    tail=2.**(-800)
    bound=exp(-sqrt(y*log(2)/5))/(sqrt(2)-1)
    if not 0<finite or finite+tail>bound:raise ArithmeticError
print("six geometric-mixture envelopes with explicit tail verified")
