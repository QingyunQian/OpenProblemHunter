from scipy.integrate import quad
from math import pi,sqrt
for r in (.00063,.105,.5):
    for B in (.07,1,5):
        s=1-r
        z=sqrt(B*s/r)
        h2=1+B/r+2*z
        def Q(t):return r*(t*t+1)/(t*t+s)
        def integ(f):return 2/pi*quad(f,0,float('inf'),epsabs=1e-11,epsrel=1e-11)[0]
        e=integ(lambda t:1/(Q(t)*t*t+B))
        K=integ(lambda t:Q(t)*B/(Q(t)*t*t+B))
        print(r,B,K,e,e*K)
        assert abs(e*K-(1+z*r/s/h2))<1e-9
