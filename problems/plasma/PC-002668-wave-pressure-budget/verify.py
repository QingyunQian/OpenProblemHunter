"""Wave-energy budget per proton-electron pair. Kilometer/second, K, eV."""
from itertools import product
from math import log,sqrt,exp,pi
from scipy.integrate import quad
from scipy.constants import proton_mass as mp,mu_0,elementary_charge as qe,k
X=203/14
u=mp*1e6/qe
def budget(N=2.15,b=.53,v=.58,cp=.60,ce=.61,db=104,dv=98,
           Tp=600000,Te=610000,y0=.0):
    # y = VA / V = (Phi_B / Phi_mass) sqrt(rho/mu0)
    if not y0:
        # Figure 3 numerical scale taken in T m^2. See unit cross-check in proof.
        y0=6.0e13/1.33e8*sqrt(mp*3400e6/mu_0)
    y1=y0*X**(-N/2)
    work=u*db**2*(N+2*b)/(4*b)*(1-X**(-2*b))
    heat=lambda T,c: k*T/qe*(N-1.5*c)/c*(1-X**(-c))
    hp,he=heat(Tp,cp),heat(Te,ce)
    drop=lambda d,a:u*d**2*(1.5+y0-(1.5+y1)*X**(-2*a))
    velocity_work=u*dv**2*(N+2*v)/(4*v)*(1-X**(-2*v))
    return y0,y1,work,hp,he,drop(db,b)-work,drop(dv,v)-velocity_work
y0,y1,W,hp,he,qb,qv=budget()
print('V at 14 and 203',*(round(60*log(x)+121,2) for x in [14,203]))
print('VA/V, start/end %.4f %.4f'%(y0,y1))
print('VA km/s',*(round(y*(60*log(x)+121),2) for x,y in [(14,y0),(203,y1)]))
print('Wave-action endpoint/start amplitude %.4f'%((1+y0)/(1+y1)*sqrt(y1/y0)))
print('db,dv fitted amplitude ratios %.4f %.4f'%(X**(-.53),X**(-.58)))
print('Magnetic work %.2f, heating need p/e %.2f %.2f, sum %.2f'%(W,hp,he,hp+he))
print('Magnetic and velocity WKB closure heat %.2f %.2f'%(qb,qv))
print('Measured wave-flux drop minus work %.2f, fraction %.3f'%(263-W,(263-W)/(hp+he)))
print('Required measured flux drop %.2f'%(W+hp+he))
print('Required db0, all else fixed %.2f'%(104*sqrt((hp+he)/qb)))
dropmax=u*(.5*98**2+104**2+y0*98*104
           -.5*98**2*X**(-1.16)-104**2*X**(-1.06)+y1*98*104*X**(-1.11))
print('Transverse two-amplitude Cauchy upper, drop and heat %.2f %.2f'%(dropmax,dropmax-W))
print('Inferred radial field at 1 AU in nT %.3f'%(6.e13/(1.496e11)**2*1.e9))
# Non-dissipative check using the integrated pressure work for an arbitrary shape.
N=2.15
def check(U):
    # W = [U(1)-U(X)]/2 + N/2 integral U d(log x)
    w=(U(1)-U(X))/2+N/2*quad(lambda t:U(exp(t)),0,log(X))[0]
    return u*((1.5+y0)*U(1)-(1.5+y1)*U(X)-w)
wave=lambda x:104**2*x**(-N/2)*(1+y0)**2/(1+y0*x**(-N/2))**2
assert abs(check(wave))<1e-9
assert abs(check(lambda x:104**2*x**(-1.06))-qb)<1.e-8
print('Wave-action conserving residual < 1e-9 eV')
corners=[budget(N,b,.58,cp,ce,d,98,Tp,Te,y)
         for N,b,cp,ce,d,Tp,Te,y in product((2.13,2.17),(.51,.55),(.57,.63),(.60,.62),
                 (99,109),(560000,640000),(570000,650000),(.85,1.07))]
for tag,fn in [('work',lambda a:a[2]),('heat demand',lambda a:a[3]+a[4]),
               ('magnetic closure',lambda a:a[5]),
               ('fraction for +15 eV observed drop',lambda a:(278-a[2])/(a[3]+a[4])),
               ('magnetic fraction',lambda a:a[5]/(a[3]+a[4]))]:
    z=[fn(a) for a in corners]
    print(tag,'%.3f ... %.3f'%(min(z),max(z)))
