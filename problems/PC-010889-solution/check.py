# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import gamma, roots_jacobi
from scipy.integrate import quad
# Remove both integrable endpoint powers by Gauss-Jacobi quadrature.
# e^{i k x} and e^{-i k x} differ here. Test the sign explicitly.
for a,b in [(-.42,.61), (-.29,0.), (0.,-1.3), (1.2,.7), (1.,0.)]:
    delta=complex(a,b)
    C=abs(gamma(1+delta))**2/(2*np.pi*gamma(1+2*a))
    u,w=roots_jacobi(96,2*a,2*a)
    x=np.pi*(u+1)
    weight=C*np.pi*w*(2*np.sin(x/2)/(1-u**2))**(2*a)*np.exp(b*np.pi*u)
    F=1.+0j
    eps=[]
    for k in range(13):
        direct=weight @ np.exp(-1j*k*x)
        eps.append(abs(F-direct))
        F*= (k-delta.conjugate())/(k+1+delta)
    assert max(eps)<2e-9
    xs=np.linspace(.01,2*np.pi-.01,800)
    # Check the harmonic identity using the original SDE coefficients.
    drift=np.real((np.exp(-1j*xs)-1)*(-1j*delta))
    diffusion=abs(np.exp(-1j*xs)-1)**2/2
    assert np.max(abs(drift+diffusion*(a/np.tan(xs/2)+b)))<5e-14
    print("a,b",a,b,"normalization %.8f"%weight.sum(),"coefficients 0..12 OK")
for y in [-18.,-4.,-.1,.07,2.,30.]:
    v=quad(lambda t:2*t*np.cos(y*(1-t)),0,1,epsabs=1.e-12)[0]
    assert abs(v-(2*np.sin(.5*y)/y)**2)<1.e-12
print("beta=2, delta=1 normalization and both signs OK")

# Finite-size checks for the separate origin theorem.
from pathlib import Path
import runpy
runpy.run_path(str(Path(__file__).resolve().with_name("origin.py")),run_name="__main__")
