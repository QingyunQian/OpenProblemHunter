"""Finite-interval vortex clocks and tail-curve registration.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from scipy.optimize import minimize_scalar
from pathlib import Path
data=np.loadtxt(Path(__file__).with_name("contours.csv"),delimiter=",",skiprows=1,
                usecols=(2,3,4,5,6))
times = np.sqrt(data[:10])
R=1300/140
print('R_high/R_low',R)
for r,v in zip([140,240,390,650,1300],times.T):
    print('relative clock at R=%4d: %.4f to %.4f; h=0 prediction %.4f'%
           (r,v.min(),v.max(),1300/r))
G=np.median(times[:,0])
print('clock ratio median %.6f, inferred core scale ratio from fixed outer-speed matching %.6f'%(G,G/np.sqrt(R)))
# Register tails on common interior rows. Remove even a free overall horizontal gain.
H,L=np.log(data[10:14]),np.log(data[14:])
def error(s,cols):
    # nominal high/low (eta_K / extreme length) ratio s
    shift=np.log2(s/2)
    y=np.arange(1,3)+shift
    logL=np.array([np.interp(y,np.arange(4),v) for v in L.T]).T
    e=(H[1:3]-logL)[:,cols]
    return np.std(e)
fixed=[2,G/np.sqrt(R),np.sqrt(G),np.sqrt(R)]
for cols in [slice(None),slice(1,4),slice(2,5)]:
    fit=minimize_scalar(lambda s:error(s,cols),bounds=(1,4),method='bounded')
    print('fit %.5f log rms %.5f; fixed candidates'% (fit.x,fit.fun),
          ['%.5f:%.5f'%(s,error(s,cols)) for s in fixed])
    assert abs(fit.x-2)<.22 and error(np.sqrt(R),cols)>3*fit.fun
M=2.
print('using caption matched distance ratio M=2')
print('rotation Reynolds ratio G/M^2 %.5f to %.5f'%(times[:,0].min()/M**2,times[:,0].max()/M**2))
print('inferred secants beta %.6f, alpha %.6f, velocity drift %.6f'%
      (np.log(G)/np.log(R),np.log(M)/np.log(R),G/(M*np.sqrt(R))))
print('constant-prefactor local gamma integrated brackets')
print([R**(g/(2*(2-g))) for g in [.60,.75]])
print('literal variable-power length ratio %.5f vs integrated for linear gamma in log R %.5f'%
      (1300**.3/140**(.6/2.8),np.exp(np.log(R)*(np.log(1.4/1.25)/.15-.5))))
for g in [.60,.675,.75]:
    beta=1/(2-g)
    h=(1-beta)/(1+beta)
    assert abs(2/(1+h)-(1+beta))<1e-12
    print('gamma %.3f: h_L %.6f, h_T=0, local beta %.6f'%(g,h,beta))
