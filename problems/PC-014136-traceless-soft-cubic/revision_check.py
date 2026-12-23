"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
from math import sin,pi,log1p
def verify_budget():
    g=1.e-30
    x=2*sin(5.e-5)**2
    a=1/(4*pi*pi)
    r,p=[-z*log1p(4/z)/(16*pi*pi) for z in (2*g,4*g)]
    delta=(g-p)/2
    u=2.435e27*1.e-54/(.2*2.435e27)**3
    linear_target=1e-4
    linear_epsilon=linear_target**2/a
    squared_epsilon=1e-4/a
    if not (abs((a*linear_epsilon)**.5-linear_target)<1e-17 and
            abs(squared_epsilon/linear_epsilon-10000)<1e-9):
        raise ArithmeticError("linear vs squared mass ratio")
    print("epsilon for linear ratio 1e-4 and squared ratio 1e-4",linear_epsilon,squared_epsilon)
    numbers=[3*delta,-6*r,x*x/a,linear_epsilon,x*x/(12*a),x*x/(6*a),2*x/3,u,u*x**3]
    for v,b0 in zip(numbers,[4.12e-30,5.30e-30,9.87e-16,3.95e-7,8.22e-17,1.64e-16,3.33e-9,2.11e-107,2.64e-132]):
        if abs(v/b0-1)>.01:raise ArithmeticError(v)
    print("matching, sensitivities and gravity budgets",numbers)
    print("shifted linear and quadratic",6*(r-p)+3*delta**2,-6*r+3*delta)
verify_budget()
print("Issue 5129 revision checks passed")
