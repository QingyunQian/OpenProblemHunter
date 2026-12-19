from math import sqrt,pi
from statistics import NormalDist
for n in (1,2,5,20):
    p=NormalDist(0,1/sqrt(2*n))
    bins=[-20,-1,-.1,0,.1,1,20]
    w=[p.cdf(b)-p.cdf(a) for a,b in zip(bins,bins[1:])]
    if abs(sum(w)-1)>1e-13:raise ArithmeticError
    print(n,"probability near zero",round(w[2]+w[3],9))
for N in (10,100,1000):
    print(N,"expected H^-2 norm squared",round(sum(.5*n/(1+n*n)**2 for n in range(1,N+1)),9))

# H=hbar=1. Check the complex cap solution, current velocity,
# and flux through the tilted surface eta = constant + slope*q.
from math import sin,cos,tan,exp
from cmath import exp as cexp
for n in (2,3,9,37):
    def f(t):return (n*cos(t)-1j*sin(t))*cexp(1j*n*t)
    def sigma(t):return sqrt(((n*cos(t))**2+sin(t)**2)/(2*n*(n*n-1)))
    for t in (.3,1.,1.55):
        h=1e-6
        deriv=(f(t+h)-f(t-h))/(2*h)
        K=deriv/f(t)/cos(t)**2
        if abs(2*K.imag*sigma(t)**2-1)>1e-7:raise ArithmeticError
        if abs(K.real*cos(t)**2-(sigma(t+h)-sigma(t-h))/(2*h*sigma(t)))>1e-6:raise ArithmeticError
    total=0.
    for j in range(16000):
        q=(j+.5)*.001-8
        t=.8+.04*q
        z=q/sigma(t)
        vel=-(n*n-1)*sin(t)*cos(t)*q/((n*cos(t))**2+sin(t)**2)
        total+=.001*(1-.04*vel)*exp(-.5*z*z)/(sqrt(2*pi)*sigma(t))
    if abs(total-1)>1e-9:raise ArithmeticError
    print("moving mode and tilted flux",n,round(total,10))
