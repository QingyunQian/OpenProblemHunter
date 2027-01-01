from scipy.special import polygamma
from scipy.optimize import brentq
from math import log
def skew(a):return -polygamma(2,a)/polygamma(1,a)**1.5
def ek(a):return polygamma(3,a)/polygamma(1,a)**2
def invert(g):return brentq(lambda a:skew(a)-g,0.01,100)
a,b=invert(1.14),invert(.74)
u=(4*a-b)/3
v=(b-a)/3
print("nominal alpha skew and excess",skew(1.5),ek(1.5))
print("inferred shapes, effective growth power",a,b,log(b/a,2))
print("floor, bulk coefficient, independent quadrupling skew",u,v,skew(4*a))
for R in (2,4,8,16):
    x=u+v*(R/2)**2
    print("R,shape,skew,excess",R,x,skew(x),ek(x))
assert min(u,v)>0
