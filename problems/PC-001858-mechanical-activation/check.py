from math import exp,log,erfc,sqrt
for f in (lambda e:exp(-e),lambda e:(exp(-e)+exp(-e/3))/2,lambda e:erfc(sqrt(e)),lambda e:1/e):
    s=[log(f(j)/f(j+1)) for j in range(1,5)]
    print([round(x,8) for x in s])
    if (abs(s[0]-1)<1e-10)!=(max(s)-min(s)<1e-10):raise ArithmeticError

from math import pi,acos,cos
m=16384
for q in (.1,.5,1.,1.5,1.9,2.,2.2):
    theory=acos(q-1)/pi if q<2 else 0.
    direct=sum(1+cos(2*pi*(j+.5)/m)>q for j in range(m))/m
    if abs(direct-theory)>2/m:raise ArithmeticError
print("seven fixed-amplitude two-source tail probabilities verified")
