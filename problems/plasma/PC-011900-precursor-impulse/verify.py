"""Onset intervals and conditional precursor lift. SI internally."""
from math import exp,expm1,inf,log
from scipy.integrate import quad
from scipy.optimize import brentq

def arrival(t,err,latency,path,speed):
    return (t-err-latency[1]+path[0]/speed[1],
            t+err-latency[0]+path[1]/speed[0])
def order(w,t,e):
    return "late" if w[0]>t+e else ("early" if w[1]<t-e else "overlap")

def work(name,t,v0,v1):
    acc=(v1-v0)/t
    print(name,"a (m/s2), rise (Mm), kinetic increment (MJ/kg)",
          round(acc,6),.5*(v1+v0)*t/1.e6,.5*(v1*v1-v0*v0)/1.e6)

# Cheng et al., 2012 March 13 case. Approximate times and velocities.
work("precursor 1",25*60,5e3,25e3)
work("precursor 2",15*60,25e3,20e3)
work("fast rise",8*60,50e3,450e3)
# Axis height around the start of fast acceleration at 17:13.
T=58*60.
D=25*60.
a=20e3/D
def lift(tau):
    if tau==inf:return a*D*(T-.5*D)
    # Exact difference for a sustained forcing over D and linear velocity drag.
    return a*tau*(D+tau*exp(-(T-D)/tau)*expm1(-D/tau))
for tau in [300.,600.,1200.,2400.,inf]:
    s=lift(tau)
    test=quad(lambda r:a*((T-r) if tau==inf else -tau*expm1(-(T-r)/tau)),0,D)[0]
    assert abs(s/test-1)<1.e-10
    print("response time, lift (Mm), fraction for 10 Mm",tau,s/1.e6,1.e7/s)
print("drag timescale for 10 Mm at full attribution",brentq(lambda t:lift(t)-1.e7,20.,1500.))

# 2022 March 30 event. Projected estimates only.
work("2022 precursor",450.,10e3,10e3)
work("2022 fast",120.,10e3,150e3)
# Coronal transit stress tests. Bracket around local heating onset in seconds.
for t in [0,200,500]:
    win=arrival(t,12,(0,60),(5e6,30e6),(300e3,1500e3))
    print("arrival window, relative to lift at 0 and fast rise at 450",
          win,order(win,0,12),order(win,450,12))
# Exact degeneracy of a measured constant acceleration while the source acts.
# a_m = a0 + f*a; varying the attribution f leaves the observation fixed.
for f in [0.,.25,1.]:
    a0=a*(1-f)
    assert abs(5e3+(a0+f*a)*D-25e3)<1e-10
    print("fraction, final observed and counterfactual heights (Mm) for tau=1200 s",
          f,100.,100-f*lift(1200.)/1.e6)
print("PASS")
