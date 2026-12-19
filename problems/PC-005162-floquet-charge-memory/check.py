from math import exp
d=u=0
for w,p in [(1,.75),(3,.25)]:
    d+=p*w
    u+=p*w*exp(-w)
q=u/(d+u)
if abs(d*q-u*(1-q))>1e-14: raise ArithmeticError
print("sideband population %.9f rate %.9f"%(q,d+u))
A=[[.8,.1,.1],[.2,.7,.3],[0,.2,.6]]
v=[1,0,-1]
def step(x): return [sum(i*j for i,j in zip(row,x)) for row in A]
a,c,_=step(v)
b,E,_=step([0,1,-1])
X=[1]
for n in range(20):
    v=step(v)
    X.append(a*X[n]+sum(b*E**(n-1-j)*c*X[j] for j in range(n)))
    if abs(v[0]-X[-1])>1e-13: raise ArithmeticError
print("hidden mode recursion %.10f"%X[-1])

# Three retained sidebands, g0=beta=1. J_m by its power series.
from itertools import product
from math import factorial
def bessel(m,x):
    return sum((-1)**k*(x/2)**(2*k+m)/(factorial(k)*factorial(k+m)) for k in range(22))
J,Om,x=.4,5.,.8
def rate(nu):
    return sum(bessel(abs(k),x)**2/(1+exp(-nu-k*Om)) for k in (-1,0,1))
rminus,rzero,rplus=[rate(y) for y in (-4*J,0,4*J)]
if abs(rminus+rplus-2*rzero)>1e-14:raise ArithmeticError
for L in (4,5,8):
    for spins in product((-1,1),repeat=L):
        out=sum(-2*s*rate(-2*J*s*(spins[j-1]+spins[(j+1)%L]))
                for j,s in enumerate(spins))
        if abs(out+2*rminus*sum(spins))>1e-12:raise ArithmeticError
    print("Ising configurations, kinetic decay coefficient",2**L,round(2*rminus,12))
