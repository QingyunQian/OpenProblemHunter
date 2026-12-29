"""IRIS three-sample transfer and identifiability checks. Length in km."""
from math import erf, exp, sqrt, log, pi, hypot
from scipy.optimize import brentq
from scipy.integrate import quad

v=4.6
peak=2652/v
dt=1.9
e=.3
span=2*dt*v
print("Ratio %.6f, input span %.3f km, apparent travel %.1f km"%(peak,span,2*dt*2652))

# n(x) = n0 exp(-x^2/(2w^2)), Gaussian spread of physical response times.
def ratio(n0,w,d=dt,sigma=0.,offset=0.):
    W=hypot(w,v*sigma)
    def u(x):
        return n0*w*sqrt(pi/2)*erf((x-offset)/(sqrt(2)*W))
    return quad(lambda z:u(v*(z+d))-u(v*(z-d)),-e/2,e/2,epsabs=1e-10)[0]/(2*d*v*e)
for n0 in (1000,10000):
    w=brentq(lambda w:ratio(n0,w)-peak,1e-4,100.)
    assert abs(ratio(n0,w)-peak)<1e-7
    print("Peak %d width sigma %.6f km FWHM %.6f km"%(n0,w,sqrt(8*log(2))*w))
    print("Cadence 0.5, 1.9, 4, 12 s:",*[round(ratio(n0,w,d=d),3) for d in (.5,1.9,4.,12.)])
    print("At 1.9 s, response rms 0.5, 2, 5 s:",*[round(ratio(n0,w,sigma=u),3) for u in (.5,2.,5.)])
    shift=brentq(lambda x:ratio(n0,20.,offset=x)-peak,0.,140.)
    print("Broad width sigma 20 km, centered %.3f, required offset %.5f km, moving fraction %.6f"%(
        ratio(n0,20.),shift,peak/n0))
    print("Uniform-core half-maximum length upper bound %.5f km"%(2*span*peak/n0))
    print("Uniform-speed exposure trail %.1f km"%(n0*v*e))
# Two equal displacements hidden in exposure gaps: triangular profiles for audit.
b=100.
gap=v*(dt-e)
for n0 in (1000,10000,100000):
    radius=(peak-b)*dt*v/(n0-b)
    # Triangles fit for the higher peaks. Interior integral is radius*(n0-b).
    if radius>=gap/2:
        continue
    n=lambda x:b+sum((n0-b)*max(0.,1-abs(x-c)/radius) for c in (-v*dt/2,v*dt/2))
    for start in (-v*dt,0):
        c=start+v*dt/2
        value=quad(n,start,start+v*dt,points=[c-radius,c,c+radius])[0]
        assert abs(value-2652*dt)<1e-7
    print("Gap peak %d triangular half-width %.6f km, both steps %.1f km"%(n0,radius,value))
