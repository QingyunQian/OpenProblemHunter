"""Checks of the single-field example. Frequencies are cycles/nm."""
from math import exp, log, sqrt, isclose

fm, fp, width = .655, .700, .075
c = (fm**2+fp**2)/2
d = (fp**2-fm**2)/(2*width)
lam = 2*d/(1-d*d)

def check(test):
    if not test:
        raise ValueError("check failed")

def response(z,polarity):
    return (1+polarity*lam*z)/(1+z*z)

def at(f,p):
    return response((f*f-c)/width,p)

def h(t):
    if t <= 1:
        return t-.4
    return 2*(1.3-t)

def dh(t):
    return 1 if t < 1 else -2

def current(t,x):
    return (t-.4)/1.8*exp(x*h(t))

def density(t,x):
    return exp(x*h(t))*(1+(t-.4)*x*dh(t))/1.8

print("q0, d, lambda, secondary/main")
print("%.8f %.8f %.8f %.8f"%(sqrt(c),d,lam,d*d))
for p in (-1,1):
    main = p*d
    second = -p/d
    node = sqrt(c-p*width/lam)
    check(isclose(response(second,p)/response(main,p),-d*d))
    check(abs(at(node,p))<1e-12)
    peak = max(range(0,15001),key=lambda i:abs(at(i/10000,p)))/10000
    check(abs(peak-(fp if p==1 else fm))<1e-10)
    print("polarity %+d, main %.6f, zero %.6f, secondary %.6f"%
          (p,peak,node,sqrt(c+width*second)))
    for L in [43,54,108]:
        k=max(range(int(1.5*L)+1),key=lambda k:abs(at(k/L,p)))
        print("L %d axis peak %d/L = %.6f"%(L,k,k/L))
for j in range(1001):
    z=(j-500)/100
    check(abs((1-lam*z)*response(z,1)-(1+lam*z)*response(z,-1))<1e-12)
for x in [-.4,-.1,0,.1,.4]:
    check(isclose(current(1.3,x),.5))
    n=3000
    area=0.
    for j in range(n):
        t=.4+(j+.5)*.9/n
        check(density(t,x)>0)
        area+=density(t,x)*.9/n
        norm=t*density(t,x)/current(t,x)
        check(abs(norm-t/(t-.4)-t*x*dh(t)) < 2e-12)
        check(abs(log(current(t,x)/current(t,0))-x*h(t)) < 1e-14)
    check(abs(area-.5)<1.e-7)
print("signed identity, normalization, positivity, conserved half-band weights OK")
