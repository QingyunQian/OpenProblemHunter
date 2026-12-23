from math import exp,log,ceil,sqrt
a,b=.04,4.
u=-log((exp(-a)-exp(-b))/(b-a))
w=(b-u)/(b-a)
g=w*exp(-a)+(1-w)*exp(-b)-exp(-u)
N=ceil(2*log(600)/.002**2)
S=3.5e-17*1e14*20*(g-.02)
print([200*sqrt(x) for x in (a,u,b)],w,g,N,S)
assert N==3198465 and S>.0259 and S>2*(-2*log(1-.002/.6)+.005)
for j in range(1001):
    t=a+(b-a)*j/1000
    assert ((b-t)*exp(-a)+(t-a)*exp(-b))/(b-a)-exp(-t)<=g+1e-12
