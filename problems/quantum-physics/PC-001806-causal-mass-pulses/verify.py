"""PC-1806. Test branch readout and two limiting formulae. Python >=3.9."""
import math
import cmath
from random import Random
from itertools import product

rng = Random(1806)

def coeff(s,b):
    return (1+1j*s*b)/(2*math.sqrt(2))

for b,r in product((-1,1),repeat=2):
    x = sum(coeff(s,b)*coeff(s,r).conjugate() for s in (-1,1))
    assert abs(x-0.5*(b==r))<1e-14

# Diagonal static mass superposition, Poisson decoherence and heating.
delta=1.7
gamma=.37
target=math.exp(-gamma*delta**2/2)
for rate in (4,40,400,4000):
    g=math.sqrt(gamma/rate)
    a=[2.3,2.3-delta]
    K=[[sum(coeff(s,b)*cmath.exp(-1j*b*g*w) for b in (-1,1))
       for w in a] for s in (-1,1)]
    assert abs(sum(row[0]*row[1].conjugate() for row in K)-math.cos(g*delta)) < 1e-14
    assert abs(abs(K[1][0])**2-.5-.5*math.sin(2*g*a[0]))<1e-14
    poisson=math.exp(rate*(math.cos(g*delta)-1))
    assert abs(poisson-target)<=gamma**2*delta**4/(24*rate)
    print("rate, coherence, CSL",rate,poisson,target)

# Quadratic mode with a smooth compact pulse, testing the affine Gaussian
# readout by independent sampling of classical vacuum Wigner data.
w=1.3
def slope(t,y,s):
    a=2*t-1
    h=math.exp(1-1/(1-a*a)) if abs(a)<1 else 0.
    x,p=y
    return (p,-(w*w+s*.7*h)*x-.25*s*h)
def add(y,k,d):
    return tuple(a+d*b for a,b in zip(y,k))
def evolve(y,s,N):
    dt=1/N
    for n in range(N):
        t=n*dt
        j=slope(t,y,s)
        k=slope(t+dt/2,add(y,j,dt/2),s)
        l=slope(t+dt/2,add(y,k,dt/2),s)
        r=slope(t+dt,add(y,l,dt),s)
        y=add(y,tuple(a+2*b+2*c+d for a,b,c,d in zip(j,k,l,r)),dt/6)
    return y
def affine(s,N):
    c,d=evolve((0.,0.),s,N)
    u,v=evolve((1.,0.),s,N)
    x,y=evolve((0.,1.),s,N)
    assert abs((u-c)*(y-d)-(v-d)*(x-c)-1)<1e-8
    return u-c,x-c,c
def moments(rows):
    mean=sum(c for _,_,c in rows)/2
    vv=sum(u*u/(2*w)+x*x*w/2+c*c for u,x,c in rows)/2-mean**2
    return mean,vv
def table(N):
    return [affine(s,N) for s in (-1,1)]
r=table(160)
mu,var=moments(r)
assert abs(var-moments(table(80))[1])<1e-8
# Direct evolution, independent Gaussian initial conditions and random sign.
samples=[]
for _ in range(4096):
    qp=(rng.gauss(0,1/math.sqrt(2*w)), rng.gauss(0,math.sqrt(w/2)))
    samples.append(evolve(qp,rng.choice([-1,1]),24)[0])
v=sum((q-mu)**2 for q in samples)/len(samples)
print("affine mode mean, variance, sample variance",mu,var,v)
assert abs(v-var)<0.05
