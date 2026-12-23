from math import *
a=.04;b=4.
s=(exp(-a)-exp(-b))/(b-a)
u=-log(s);w=(b-u)/(b-a)
g=w*exp(-a)+(1-w)*exp(-b)-s
s0=3.5e-17*1e14*20*(g-.02)
print(u,w,g,s0)
for E in (.002,.003):
 print(E,ceil(2*log(6/.01)/E**2),-2*log(1-E/.6))
