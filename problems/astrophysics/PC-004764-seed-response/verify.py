"""Observer-frame timing checks. Times in hours, energies in GeV."""
import numpy as np
from scipy.signal import fftconvolve
from scipy.stats import norm

l,h=.22*24,.45*24
sl,sh=.03*24,.16*24
print("Measured decay clocks and errors: %.2f +/- %.2f, %.2f +/- %.2f"%(l,sl,h,sh))
r=np.sqrt(.3)
for reduced in (1.67,2.26):
    f=np.sqrt(reduced)
    lo=(h-f*sh)/(l+f*sl)
    z=(h-r*l)/(f*np.hypot(sh,r*sl))
    print('dispersion, ratio lower corner, residual, clock fraction ceiling',reduced,lo,z,(l+f*sl)/19)
    assert lo<1 and z<1.7

# Full pulse identifiability with a common injection and a common light-travel response.
dt=.002
t=np.arange(0,200,dt)
def Exp(tau):
    return np.exp(-t/tau)*(-np.expm1(-dt/tau))
def conv(g,k):
    return fftconvolve(g,k)[:len(t)]
common=conv(Exp(4),np.where(t<1.7,dt/1.7,0.))
for x in (1.,np.sqrt(.2)):
    f=conv(common,Exp(3.))
    g=conv(common,Exp(3.*x))
    centroid=lambda a:np.dot(t,a)/a.sum()
    lag=centroid(f)-centroid(g)
    assert abs(lag-3*(1-x))<2.e-6
    print("Common injection and smearing: low minus high centroid %.6f h"%lag)
# Distinct nonnegative injections give identical observed histories in either model.
# Delta impulse plus continuing source in a discrete exponential recursion.
for x in (1.,np.sqrt(.2)):
    for d,T,shift in [(3.,l,2.4),(3.*x,h,0.)]:
        target=np.where(t>=shift,np.exp((shift-t)/T),0.)
        rho=np.exp(-dt/d)
        source=target-rho*np.r_[0.,target[:-1]]
        assert source.min()>=-1e-13
        out=conv(source,np.exp(-t/d))
        assert np.max(abs(out-target))<1e-10
print("Two families of positive source reconstructions: max residual <1e-10")
