"""Mean mass and energy budget on latitude bands. Distances in solar radii."""
from math import log,exp,sin,cos,tan,pi,sinh,atan,sqrt
from scipy.constants import proton_mass as mp,elementary_charge as qe
from scipy.integrate import quad

U=log(203/14)
p=log(1.49)/U
E0=700.   # eV per transported pair, fitted curve
E=lambda u:E0*exp(p*u)
print('Fit exponent %.6f, from 40 to 58 percent %.6f %.6f'%(p,log(1.40)/U,log(1.58)/U))
print('E start, end, required difference %.2f %.2f %.2f'%(E(0),E(U),E(U)-E0))
for b in [5,10,20,30]:
    t=tan(b*pi/180.)
    print('Half-width %2d deg, required side/radial %.5f (%.5f to %.5f), equivalent angle %.3f deg'%
          (b,t*p,t*log(1.40)/U,t*log(1.58)/U,atan(t*p)*180/pi))
# Exact steady mean-budget examples with zero net lateral mass.
h,G=.1,4.
N=sinh(G*h)/(G*h)
for f in [0,.25,.5,.75,1]:
    nu=f*p/G
    drift=-(1-f)*p/G
    def center(u):return drift*u
    def field(u,s):return E0/N*exp(f*p*u-G*s)
    def sides(u):
        lo,hi=center(u)-h,center(u)+h
        return nu*(field(u,lo)-field(u,hi))/(2*h)
    for i in range(51):
        u=i*U/50
        lo,hi=center(u)-h,center(u)+h
        mean=quad(lambda s:field(u,s),lo,hi)[0]/(2*h)
        assert abs(mean-E(u))<1.e-8
        assert abs(sides(u)-f*p*E(u))<1.e-8
    lateral=quad(sides,0,U)[0]
    assert abs(lateral-f*(E(U)-E0))<1.e-8
    vmax=nu/sqrt(1-(abs(center(U))+h)**2)
    print('f=%.2f lateral eV %.3f center shift %.4f max |Jb/Jr| %.5f'%(f,lateral,center(U),vmax))
print('Between-face specific energy ratio %.4f'%exp(2*G*h))
# Conditional Cauchy cap for the mean-field Poynting flux with radial matter flow.
def cap(u,Sr):
    Va=268.*(1+(60./279.34)*u)*exp(-2.15*u/2)
    return sqrt(Sr*mp*1.e6*Va**2/qe)
for Sr in [10.,20.,40.]:
    area=quad(lambda x:cap(x,Sr),0,U)[0]
    bmax=atan(cap(U,Sr)/(p*E(U)))*180/pi
    bint=atan(area/(E(U)-E0))*180/pi
    print('Sr %.0f eV: end cap %.2f eV, outer and integrated half-width limits %.3f %.3f deg'%
          (Sr,cap(U,Sr),bmax,bint))
