'''Symbolic identities and a direct equal-nome product series check.'''
import sympy as sp
from math import pi
import cmath
s,w=sp.symbols('s w',real=True)
R=sp.Rational
a=R(1,3)
def B(z):return z**3-3*z**2/2+z/2
def poly(t,outer):
    return sp.expand(sum(B(d+t+(0 if outer else 1))+B(d-t+1) for d in [-a+s,-a-s,-a]))
A=poly(0,False);H=poly(R(1,2),True)
assert A==2*s*s-R(2,9) and H==R(5,18)-4*s*s
assert sp.simplify(A-6*(-a+s)*(-a-s)*(-a))==0
assert sp.expand(poly(w,False)-A-3*w*w)==0
assert sp.expand(poly(w,True)-H+6*(w-R(1,2))**2)==0
assert sp.expand(12*w**2-4*w+a-12*(w-R(1,6))**2)==0
assert 1-R(2,27)/R(3,16)==R(49,81)
assert R(3,8)*R(2,3)*R(1,3)>R(2,27)
b=sp.factor(-A/(6*(H-A)))
derivative=sp.diff(A,s)+2*b*sp.diff(H-A,s)
print('A H mass product',A,H,b)
print('derivative gap',sp.factor(derivative-2*sp.diff(A,s)/3))
assert sp.limit(derivative/(4*s),s,0)==R(5,9)
def gamma_series(x,t):
    tau=(.3+1j)*t
    Q=cmath.exp(2j*pi*tau)
    Z=cmath.exp(2j*pi*(x+2*tau/3))
    v=g=0j
    for m in range(1,int(9/t)+1):
        q=Q**m
        v+=(Z**m-(Q*Q/Z)**m)/m/(1-q)**2
        g+=2j*pi*(Z**m+(Q*Q/Z)**m)/(1-q)**2
    c=-1j*pi/(3*(.3+1j)**2)
    return v*t*t/c,g*t*t/c
x=-.31
y=x%1
for t in (.02,.005,.001,.00025):
    v,g=gamma_series(x,t)
    ev,eg=abs(v-B(y)),abs(g-(3*y*y-3*y+.5))
    print('t, scaled chiral value and derivative errors',t,ev,eg)
assert ev<.001 and eg<.002
# Exact cancellation on the real uniform clock configuration for all N
# follows by oddness. The truncated chiral check below uses that pairing.
for n in (3,4,7):
    z=sum(gamma_series(x+j/n,.01)[1]-gamma_series(x-j/n,.01)[1] for j in range(1,n))
    assert abs(z)<1e-10
print('clock cancellation, n=3,4,7')
