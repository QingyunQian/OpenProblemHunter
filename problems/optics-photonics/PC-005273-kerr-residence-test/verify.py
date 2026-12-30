"""PC-5273. Optical response and rate-equivalent tests. SI unless labeled. Apache-2.0."""
import math
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
c=299792458.
E=2.169*1.602176634e-19
k=E/(1.054571817e-34*c)
nb=2.7386
Lc=26e-6
L=50e-6
pulse=1.57e-12
P=1e-3
Ton,Toff=1e-2,9e-2
Dref=1/(nb*c*E)
Dinc=14e-12/(180*Lc*E)
Davg=Dinc*P/pulse
def avg(t):
    # Steady periodic on-window average in response to unit generation.
    h=-math.expm1(-Ton/t)
    j=-math.expm1(-Toff/t)
    return t*(1-t/Ton*h*j/(h+j-h*j))
def model(n,rise,bg,obs,beta,entry=1.):
    G=2290*math.sqrt((n*n-1)/n**5)  # micro eV
    B=1e-18*beta/G
    a=rise*math.log(10)/(2*L)
    b=bg*math.log(10)/L
    F=-math.expm1(-(a+b)*L)
    disp=a/(2*k)
    scale=entry*F*disp*B*a/E
    return G,B,a,b,F,disp,scale,obs/scale
def propagate(x,a,b,disp,q=0.):
    # Steady local bleach, fixed background and two-body loss, x=I/I_star.
    def rhs(z,w):
        v=w[0]
        u=2*v/(1+v+math.sqrt((1+v)**2+4*q*v))
        return [-(b+a*(1-u))*v,k*disp*u]
    return solve_ivp(rhs,[0,L],[x,0],rtol=1e-11,atol=1e-14).y[1,-1]
print('Dref, Dinc, Davg per W/m^2 and Dinc/Dref',Dref,Dinc,Davg,Dinc/Dref)
print('CW times in us. n, G (ueV), B (um^3), aR, abg, F, |dn|, slope/time, required time')
nc=4e-7
npulse=4e-15
G,B,a,b,F,d,H,t=model(7,.83,1.06,nc,.4)
for n,rise,bg,obs in [(7,.83,1.06,nc),(6,.85,1.,2e-7),(5,1.,.96,.05e-6)]:
    m=model(n,rise,bg,obs,.4*(n/7)**4.4)
    print(n,m[0],m[1]*1e18,*m[2:-1],m[-1]*1e6)
    print('transfer n=7 time, predicted n2 (m^2/W)',m[-2]*t)
print('equivalent cavity dispersion',npulse/(B*Dref))
print('gain factors slab/reference dispersion, finite thickness, density accumulation, product',d*B*Dref/npulse,F,a*t*nb*c,H*t/npulse)
print('gain due to 1ps/40ps/2ns alone')
for tau in [1e-12,40e-12,2e-9]:
    print(tau,H*avg(tau)/npulse,H*avg(tau)/nc)
print('S26/S28 scale check using Fig. 4 beta model and rounded linewidth scenarios')
for n,om,gam,fig in [(5,.59,.30,.89),(6,.41,.24,2.14),(7,.25,.20,3.40)]:
    gh=2.29*math.sqrt((n*n-1)/n**5)
    bet=1.41e-5*n**5.5  # micro eV um^3
    val=bet*1e-21/(c*E)*(om**2+gam**2)/(4*2169*gh*gam)
    la=(om*om+gam*gam)/(4*gh)
    corr=(la*la+gh*gh)/(om*la)
    print(n,bet,val,fig*1e-15,"S14 factor",corr)
print("S14 sensitivity 7P B (um^3), weighted time (us)",B*1e18/corr,t*corr*1e6)
print('required residence spread from observation, line OD, beta, entry')
w=[model(7,r,1.06,z,u,v)[-1]*1e6 for r,z,u,v in product([.7,.95],[.2e-6,.6e-6],[.2,.63],[.7,1.])]
print(min(w),max(w))
print('nominal lifetime(s), response(s), needed relative weight after 40ps, inter-pulse carryover')
for tau in [100e-9,200e-9,300e-9,13e-6,100e-6,300e-6]:
    z=(t-avg(40e-12))/avg(tau)
    q=0 if P/tau>700 else 1/math.expm1(P/tau)
    print(tau,avg(tau),z,q)
    assert np.isclose(H*(avg(40e-12)+z*avg(tau)),nc)
print('slope/asymptote and shape tests')
Istar=E/(a*B*t)
maximum=k*d*L
slope=k*nc/(a+b)
print('Istar, max, slope vs W/m^2, max/slope in mW/mm^2',Istar,maximum,slope,maximum/slope/1000)
half=brentq(lambda x:propagate(x,a,b,d)-maximum/2,1.e-4,1.e3)
print('half phase mW/mm^2',half*Istar/1000)
closed=(a+b)/b*math.expm1(b*L/2)/(-math.expm1(-(a+b)*L/2))
assert abs(closed-half)<2.e-9
print('q=0 exact half intensity ratio',closed)
print('I mW/mm^2, phase rad')
for i in [.01,1.,5.,10.,30.,100.]:
    print(i,propagate(i*1000/Istar,a,b,d))
assert abs(propagate(1e-5,a,b,d)/(1e-5*Istar*slope)-1)<1e-5
assert abs(propagate(1e7,a,b,d)/maximum-1)<1e-5
print('required blockade-equivalent density at unit local saturation in um^-3',1e-18/B)
print('incident 1kHz equivalent coefficient and average-intensity coefficient',npulse*Dinc/Dref,npulse*Davg/Dref)
print('nonresonant CW to resonant pulsed density contrast for quench')
print('equivalent lifetime (s) if 1/(10um) absorption, X/photon=1 and equal weight',1e6*nb*1e-5/c)
print('quadratic loss sensitivity')
A2=1e-16*1e-6/1e-9 # m^3/s
q0=A2*13e-6/B
def hq(q):
    return brentq(lambda x:propagate(x,a,b,d,q)-maximum/2,1e-6,1.e6)*Istar/1000
for q in [0,1,10,q0]:
    print('q, phase(10), Ihalf',q,propagate(1e4/Istar,a,b,d,q),hq(q))
for target in [10,15,20]:
    q=brentq(lambda u:hq(u)-target,0,1e3)
    print('Ihalf target, largest q, Bslow/B >=, yield <=' ,target,q,q0/q,(t/13e-6)*q/q0)
print("S14 sensitivity, Ihalf <=20 implies minimum relative leverage",corr*q0/q)
print('leverage, feeding fraction, saturation density, Ihalf with two-body loss')
for r in [1,10,100,500]:
    print(r,t/13e-6/r,1e-18/(B*r),hq(q0/r))
print('PASS')

for gain in [.01,.1,1.,10.,100.]:
    _,B1,a1,b1,F1,d1,_,t1=model(7,.83,1.06,nc,.4*gain)
    np.testing.assert_allclose(half*E/(a1*B1*t1),half*F1*d1/nc,rtol=1e-12)
    print('gain, fitted us, half intensity',gain,t1*1e6,half*F1*d1/nc)
