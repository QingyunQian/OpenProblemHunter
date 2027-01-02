from math import pi,sqrt,hypot
from scipy.integrate import quad
def L(m,b):return sqrt(.5*(m*m+hypot(m*m,b)))
def integral(m,b):
    return quad(lambda p:p*p/((p*p+m*m)**2+b*b),0,float("inf"),epsabs=1.e-12)[0]
for b in [.001,.01,.1,1.]:
    for m in [1.,.3,0.]:
        assert abs((4/pi)*integral(m,b)*L(m,b)-1)<1e-10
    ratio=.6*L(1.,b)/L(.3,b)
    print("Gamma*omega/m1^2",b,"rate ratio",ratio,
          "uniform fixed shift ratio",.09*ratio,
          "softening ceiling ratio",.6*L(1.,b)/L(0.,b))
# Three-frequency inversion in the relaxational regime
for m in [1.,.3,.05]:
    b=.02
    omega=[1.,4.,16.]
    rate=[1/L(m,b*w) for w in omega]
    z=[(rate[0]/R)**2 for R in rate]
    y=(1-z[1]**2/16)/(1-z[1]/16)
    z3=.5*(y+sqrt(y*y+4*256*(1-y)))
    print("gap",m,"rates",rate,"inferred y",y,"ratio squared, direct vs predicted",z[2],z3)
    assert abs(z3-z[2])<1.e-9 and 0<=y<=1
