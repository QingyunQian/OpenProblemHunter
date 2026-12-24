def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,acosh,sqrt
def f(t):return (2*t+sqrt(1-t*t)-t*t*acosh(1/t))/pi
def calc(n):
    ts=[(i+.5)/n for i in range(n)]
    def avg(g):return 4*sum(g(t)*sqrt(1-t*t) for t in ts)/pi/n
    check(abs(avg(lambda t:t)-4/(3*pi))<1e-5)
    return avg(f)
F=calc(100000)
check(abs(F-calc(20000))<1e-6)
for b in (0,2/pi,4/pi):
    value=F-1-8/(3*pi)+b*(F-1-1/pi)
    check(value<0)
    print(b,"bulk",round(F,7),"correction",round(value,7))
# Half-integer Bessel order 1/2, exact zeros n*pi and beta=2*pi as a cut disk limit.
for n in [1000,10000,100000]:
    x=n*pi
    t=.5/x
    stat=2*t/pi+n*(n-1)*pi/x**2
    check(abs(x*(stat-f(t))+1+t/2)<.01)
print("exact radial sum test passed")
