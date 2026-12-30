from math import pi,sqrt
T=310
k=1.380649e-23
t=3600
for a,r in [(.002,.0002),(.003,.00025),(.004,.0003)]:
 A=pi*a*a
 R=2*pi*a/(1.67*pi*r*r)
 for g,c in [(1e-7,5e-12),(1e-6,3e-12)]:
  G=g
  C=c
  sat=(A*8.01e-9/(R*C))**2
  s=sqrt(6*t*G/(2*k*T))*sat/.010
  print(a,r,R,g,c,sqrt(sat),s,8/sqrt(s))
