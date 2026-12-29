# SPDX-License-Identifier: Apache-2.0
"""PC-1446. Digitized Figure 5, rate fits and two-dimensional obstacle simulation."""
import numpy as np
from scipy.optimize import minimize_scalar

# Fig. 5, at 720 dpi, upper left of the crop at (3770,610).
x = np.array([553,584,616,639,656,674,698,731,790,863,946,1043])
y = np.array([1307,1300,1291,1277,1265,1235,1192,1135,1027,830,563,466])
stress = 40*(x-69)/(1397-69)
rate = 40*(1310-y)/(1310-95)

def fit(kind, p=4, j=None, stress=stress, rate=rate):
    train = np.arange(len(rate))!=j
    def model(scale):
        if kind=='extra':
            return -142**4/(stress**2+scale**2)**2
        return -(scale/stress)**p+(np.log(stress/24) if kind=='linear' else 0)
    def predict(scale):
        logf=model(scale)
        tmp=np.exp(logf-logf[train].max())
        return tmp*(tmp[train]@rate[train])/(tmp[train]@tmp[train])
    def obj(scale):
        return np.linalg.norm((predict(scale)-rate)[train])
    s=minimize_scalar(obj,method="bounded",bounds=(1,180) if kind=='extra' else (1,40)).x
    return s,predict(s)[0]*np.exp(-model(s)[0]),predict(s)

for kind,p in [('base',4),('linear',4),('base',2),('extra',4)]:
    s,b,pr=fit(kind,p)
    err=np.sqrt(np.mean((rate-pr)**2))
    loo=np.array([fit(kind,p,j)[-1][j] for j in range(len(rate))])
    print(kind,p,"scale, prefactor, rms, loo-rms",round(s,4),"%.6g"%b,
          round(err,4),round(np.sqrt(np.mean((loo-rate)**2)),4))

s,b,pr=fit('base')
rng=np.random.default_rng(12305)
S=[]
for _ in range(400):
    x1=stress+rng.uniform(-.15,.15,len(x))
    y1=np.maximum(rate+rng.uniform(-.22,.22,len(y)),0)
    S.append(fit('base',stress=x1,rate=y1)[0])
print('coordinate perturbation, 2.5/50/97.5 percentiles',np.round(np.percentile(S,[2.5,50,97.5]),4))
print('stress, rate, geometric fit')
for triple in zip(stress,rate,pr):
    print(*[round(z,3) for z in triple])
print('thermal model minimum, MPa',(64*np.pi*.01*1e-9/(3*(2e-11)**2*1.380649e-23*298))**.25/1e6)
# Radius in micrometres. Effective release tension in J/m^2.
tension=1e-3
compliance=2e-11
def radius(z):
    return 4*tension/(compliance*(z*1.e6)**2)*1.e6
density=1/(np.pi*radius(s)**2)
print('effective gap scale, obstacle density',radius(s),density)
print('median distance',radius(s)*np.sqrt(np.log(2)))
print('radii at 14.5,20,24,30 MPa',np.round(radius(np.array([14.5,20,24,30])),5))
print('grain consumption bound for 5h per mm^2 at 30 MPa',300*b*np.exp(-(s/30)**4))
# Independent point clouds on a circular boundary patch of radius 1.25 um.
# Conditional on count, use uniform area coordinates on the patch.
n=120000
R=1.25
counts=rng.poisson(np.pi*R**2*density,n)
idx=np.repeat(np.arange(n),counts)
obs=R*np.sqrt(rng.random(len(idx)))
angle=2*np.pi*rng.random(len(idx))
nearest=np.full(n,R)
np.minimum.at(nearest,idx,np.hypot(obs*np.cos(angle),obs*np.sin(angle)))
frac=np.mean(nearest[:,None]>=radius(stress),axis=0)
target=np.exp(-(s/stress)**4)*(radius(stress)<=R)
print('absolute Monte Carlo error',round(np.max(abs(frac-target)),6))
assert np.max(abs(frac-target))<.006
assert np.all(radius(stress)<R)
assert 20<s<26
