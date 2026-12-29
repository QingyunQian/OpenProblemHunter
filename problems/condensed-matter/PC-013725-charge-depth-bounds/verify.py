"""Depth bounds, field-dependent charge populations and figure-level checks.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
h=15.
def wt(z,d=19.25):
    return (d**-3-(d+z)**-3)/(d**-3-(d+h)**-3)
def inv(a,d=19.25):
    return brentq(lambda z:wt(z,d)-a,0.,h)
print('d, top 0.45nm weight, min PL loss for 25% and 30%, bottom 3nm weight')
for d in [17.22,19.25,21.28,26.1]:
    print('%.2f %.5f %.5f %.5f %.5f'%(d,wt(.45,d),inv(.25,d)/h,inv(.30,d)/h,1-wt(h-3,d)))
    assert wt(.45,d)<.1
print('standoff for 3%% PL to allow 30%% NV loss %.4f nm'%brentq(lambda d:wt(.45,d)-.30,1,19))
# Extremal signed redistribution. Unit darkening, opposite unit gain.
for target in [.25,.30]:
    b=brentq(lambda b:wt(b+.45)+wt(h-b)-1-target,0.,6.)
    print('target %.2f requires gain mass >=%.6f nm equivalent, loss mass >=%.6f'%(target,b,b+.45))

def pl(V,H,D=2.,profile=lambda z:1.):
    q=min(abs(V)/3.,1)*min(abs(V)/(.2*H),1)*.45/D
    l,r=(0,D) if V>0 else (H-D,H)
    return q*quad(profile,l,r)[0]/quad(profile,0,H)[0]
for H in [9.5,10,15,80]:
    print('PL loss at H=',H,', V=0.75,1.5,2,3',np.round([pl(V,H) for V in [.75,1.5,2,3]],6))
for name,H,f in [('implanted',18,lambda z:1+z/18),('stacked',19,lambda z:float(z<4))]:
    print(name,'losses at -3,3 V',np.round([pl(V,H,profile=f) for V in [-3,3]],6))

# Approximate central densities and asymmetric bars read from S26(b), ppm.
V=np.arange(-4,5)*.8
Y=np.array([28.3,30.9,33.5,38.9,37.6,39.,33.7,30.7,28.8])
low=np.array([25.4,26.6,29.5,32.3,33.6,33.1,30.,26.7,24.5])
high=np.array([32.4,37.3,38.6,47.1,42.2,46.3,38.3,36.6,36.1])
C=V**2/(V**2+1.7**2)
f=wt(5)*.5*C
pred=38.5*(1-f)
print('NV voltage, central ppm, model ppm, fractional loss')
for x,y,p,l in zip(V,Y,pred,f):print('%+.1f %.1f %.3f %.5f'%(x,y,p,l))
print('NV inside plotted bars',np.sum((pred>=low)&(pred<=high)),'of',len(Y))
assert np.all((pred>=low)&(pred<=high))
print('rms discrepancy %.4f ppm, constant %.4f ppm'%(np.sqrt(np.mean((pred-Y)**2)),np.std(Y)))
for D in [5,8,15]:
    print('equivalent NV depth %.1f, responsive fraction %.5f, predicted PL at 3.2 V %.6f'
          %(D,.5*wt(5)/wt(D),.5*wt(5)/wt(D)*C[-1]*D/15))
print('all density checks passed')
