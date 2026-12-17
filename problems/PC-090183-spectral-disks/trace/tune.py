from scipy.optimize import brentq
for k in range(1,7):
 H=(1+2/k)**2
 def abc(a):
  t=(H-1)/(H-(1-a)/3)
  f=(1-a)/3-(1-t)/(k*t)
  g=1/t-(1-a)/3
  return t,f,g
 a=brentq(lambda a:2*abc(a)[1]*abc(a)[2]-a*(abc(a)[2]+2*abc(a)[1]),0,.6)
 t,f,g=abc(a)
 print(k+2,a,t,1/H/t/(1-t),g,f)
