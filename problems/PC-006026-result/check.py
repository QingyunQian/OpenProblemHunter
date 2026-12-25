def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import sqrt,exp,log
def mul(a,b):
 p,q,r,s=a
 x,y,z,w=b
 return p*x+q*z,p*y+q*w,r*x+s*z,r*y+s*w
def inv(a):
 p,q,r,s=a
 d=p*s-q*r
 return s/d,-q/d,-r/d,p/d
def fn(a,f):
 p,q,r,s=a
 b=(p+s)/2
 d=sqrt(((p-s)/2)**2+q*r)
 u=(f(b+d)+f(b-d))/2
 v=(f(b+d)-f(b-d))/(2*d)
 return u+v*(p-b),v*q,v*r,u+v*(s-b)
def prop(w,s,h):
 e=.02*w**.27/(1-.04j*w)
 a=(1.4-.13j*w,.12+1j*s*w*e,.12-1j*s*w*e,1-.11j*w)
 return fn(a,lambda x:exp(1j*h*w/sqrt(x)))
def test(w,s):
 def M(h):
  return mul(mul((1,.4j,-.12,1-.3j),prop(w,s,h)),(1,.1*w,-.12j,.7))
 return fn(mul(M(.45),inv(M(.25))),lambda x:(.2j*w/log(x))**2)
for w in (.35,.5,1,1.7,3,5):
 a,b,c,d=[(x-y)/2 for x,y in zip(test(w,1),test(w,-1))]
 e=sqrt((a*a+2*b*c+d*d)/2)/w
 check(abs(e-.02*w**.27/(1-.04j*w))<1.e-11)
 print(w,round(e.real,7),round(e.imag,7))
from math import log as ln
for r in (1.7,10):print(r,ln(1.05/.95)/ln(r))
