"""Interval and dynamical tests on published helium resonator measurements.
SPDX-License-Identifier: Apache-2.0
"""
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

D,a0,b,kappa = 500e-9,0.15e-9,4.1e-9,9.97e-8
nu = kappa/(4*np.pi)*np.log(D/a0)
Om = nu*(np.pi/D)**2
pin = kappa/(2*np.pi*D)*np.log(b/a0)
data = np.genfromtxt(Path(__file__).with_name('onsets.csv'),names=True,delimiter=',',
                     dtype=None,encoding='utf8')
assert data.shape==(42,)
print('Schwarz m/s %.6f, first angular frequency %.1f/s'%(pin,Om))
for name in 'CJG':
    T,U,E,F,a,ap = np.array([list(row)[1:] for row in data if row[0]==name]).T
    om = 2*np.pi*F
    # Harmonic endpoint slope normalized to the static one. Sum corrections only.
    n = np.arange(1,2002,2)[:,None]
    j = ((1-ap)-1j*a)*Om*n**2
    H = lambda sign: 1 + np.sum(8/(np.pi*n)**2*(-sign*om)/(j+sign*om),axis=0)
    amp = (np.abs(H(1))+np.abs(H(-1)))/2
    assert np.all(om/np.abs(j[0])<.006)
    print(name,'max dynamic speed correction %.8f'%np.max(np.abs(1/amp-1)))
    for count in (13,14):
        t,u,e = T[:count],U[:count],E[:count]+.00002
        lo,hi = u-e,u+e
        x = (om[:count]/a[:count]/1.e5)**2
        assert np.all(np.diff(x)<0)
        low,high = np.max(lo*amp[:count]),np.min(hi*amp[:count])
        oscillatory = np.sqrt(8*kappa*om[:count])
        relax = np.sqrt(1+(om[:count]/(a[:count]*Om))**2)
        # Grid of observation intervals has one independent row per temperature.
        M = np.array([np.ones(count),x]).T
        feasible = linprog([0.,0.],A_ub=np.vstack([M,-M]),b_ub=np.r_[hi**2,-lo**2],
                           bounds=(0,None),method='highs').success
        print(' n=%d overlap Kelvin [%.6f,%.6f] pure relaxation [%.6f,%.6f]'
              %(count,low,high,np.max(lo/relax),np.min(hi/relax)))
        print('   fixed sqrt(8 kappa omega) hits %d, rescaled intersection [%.6f,%.6f], Debye free time feasible %s'
              %(np.sum((lo<=oscillatory)&(oscillatory<=hi)),np.max(lo/oscillatory),
                np.min(hi/oscillatory),feasible))
        if count==13:
            assert (low<=high)==(name=='C')
            assert feasible==(name=='C')
            # Violation of monotonicity and of concavity of speed squared.
            gap,i,j = max((lo[j]-hi[i],i,j) for i,j in combinations(range(count),2))
            print('   largest monotonicity gap %.6f at %.3f,%.3f'%(gap,t[i],t[j]))
            def slack(i,j,k):
                w = (x[j]-x[k])/(x[i]-x[k])
                return w*lo[i]**2+(1-w)*lo[k]**2-hi[j]**2
            gap,i,j,k=max((slack(i,j,k),i,j,k) for i,j,k in combinations(range(count),3))
            print('   largest concavity gap %.7f at %.3f,%.3f,%.3f'%(gap,t[i],t[j],t[k]))
            if name=='J':
                # Conservative input perturbations. Minimize interpolation weight.
                xmin = ((om[:count]-2*np.pi)/((a[:count]+.001)*1.e5))**2
                xmax = ((om[:count]+2*np.pi)/((a[:count]-.001)*1.e5))**2
                w=(xmin[j]-xmax[k])/(xmax[i]-xmax[k])
                g=w*lo[i]**2+(1-w)*lo[k]**2-hi[j]**2
                print('   conservative Jet gap %.7f'%g)
                assert g>0 and lo[i]>lo[k]
        else:
            assert low>high and not feasible
print('interval checks passed')
