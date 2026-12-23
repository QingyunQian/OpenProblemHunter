def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt,exp,cos,sin
s=4*pi/sqrt(3)
d=2*pi*pi/(3*s)*(exp(-s/2)-exp(-s))
check(0.02<d<0.03 and s*s/16<4)
check(d/8-14/10**6-40/10**12>0.002)
# Independent radial quadrature, with the tail omitted after r=100
h=1/2000
integral=sum((i*h)*sin(s*i*h)/(1+(i*h)**6) for i in range(1,200000))*h*4*pi/s
check(abs(integral+d)<1e-7)
print("Negative Fourier lobe and contrast margins checked")
