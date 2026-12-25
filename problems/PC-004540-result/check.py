def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
for n,G,p in ((1.8,4.11,.46),(2.5,4.12,.53),(2.7,4.54,.70),(7.2,9.09,.39),(7.3,4.53,.72)):
 q=(6.7+(25.6/n if n<2.6 else 0))*(G/4.53)**2
 y=2/sqrt(1+q)
 check(abs(y-p)<.020)
 print(n,round(y,6),round((4/p**2-1)*(4.53/G)**2,5))
 for w in (1,5,10):
  z=-1j*w
  h=(q*30**3/sqrt(2))*z/(z*z+sqrt(2)*30*z+900)
  check(abs(h.real/(w*w*q)-1/(1+(w/30)**4))<1.e-12)

p=.469
for slope in (.05,.07):
    u=slope*(1-p*p/4)/sqrt(2)
    print("slope",slope,"30 meV fraction %.6f max energy %.6f"%(30*u,1/u))
    check(1/u<30)
    if slope==.07:check(1/u<10*((1-.0124)/.0124)**.25)
