def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sqrt,factorial
for m in range(21):
 e=.35
 check(sum((6*e)**k/factorial(k) for k in range(m,80))<=exp(-m+6*exp(1)*e))
for d in (1,2,3):
 for z in (1.25,1.5,1.95,2.,2.5):
  A=abs((2-z)/z)**(4/d)
  for T in (.01,.1,1.):
   if A:
    t=(A/3)**(z/2)*2**(-z/d)/T
    check(abs(A*(2*T**(d/z))**(-2/d)/(3*t**(2/z))-1)<1e-11)
  print(d,z,round(A,6),round(1-2/z,6))
