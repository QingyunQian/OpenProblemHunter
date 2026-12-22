"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from cmath import exp as phase
r=.5
H=1.
A=1+2j
C=sqrt(H*(1-r*r))
c=A.conjugate()*C+r*H
K=8+abs(A)**2+H
last=1/K
for k in range(1,9):
 rho=k/10
 vals=[]
 for j in range(512):
  w=rho*phase(2j*pi*j/512)
  y=8+abs(A+C*w/(1-r*w))**2+H*(1-rho*rho)/abs(1-r*w)**2
  check(abs(y-K-2*(c*w/(1-r*w)).real)<1e-12)
  vals.append(1/y)
 q=sum(vals)/len(vals)
 slope=(q-last)/(rho*rho-((k-1)/10)**2)
 check(2*abs(c)**2/(1+r*.8)**4/22**3<=slope<=2*abs(c)**2/(1-r*.8)**4/6**3)
 last=q
print("PC-15034 passed")
