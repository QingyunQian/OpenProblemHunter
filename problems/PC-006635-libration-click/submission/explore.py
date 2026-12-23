import numpy as np
for r in (.04,.15,.25):
 q=.5
 e=.8
 l=.9
 d=.0001
 t=1-r
 G=lambda x:np.sqrt((1-q*q)/(1-q*q*x*x))
 g=lambda x:G(x)*q*q*x/(1-q*q*x*x)
 P=1-(1-d)*G(1-r*e)
 F=t*(g(r)-(1-d)*g(r*(1-e)))/P
 y=t*(1-2*l)
 W=(G(y+r)-(1-d)*G(y+r*(1-e)))/P
 print(r,P,F,W,1-G(y+r)/G(y+r*(1-e)))
