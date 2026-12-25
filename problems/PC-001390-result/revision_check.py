# SPDX-License-Identifier: Apache-2.0
"""Single-release lower certificate and independent upper certificates."""
from math import exp,expm1,sqrt
r,a,U,V,tau=1.,.9,.45,1.,3.
def tent_mass(length):
    w=min(length/2,U/V)
    # Integrate by parts on the two ramps.
    return V*(-expm1(-r*w))*(-expm1(-r*(length-w)))/r**2
def check(x):
    if not x:raise ArithmeticError
for delay in [.1,.4,1.5,2.7]:
    t0=(delay+tau)/2
    length=tau-t0
    exact=tent_mass(length)
    N=20000
    dt=length/N
    def integrand(t):
        return exp(-r*t)*min(U,V*t,V*(length-t))
    numeric=sum(integrand((i+.5)*dt) for i in range(N))*dt
    check(abs(exact-numeric)<5e-9)
    c=2*(r+a*a)
    lower=r*exact*exp(-r*delay)*a*a*(-expm1(-c*(t0-delay)))/c
    # m RMS is bounded by a exp(-r delay) / sqrt(2r) after release.
    rms=min(1.,a*exp(-r*delay)/sqrt(2*r))
    upper=r*U*(tau-delay)*rms
    zero_prices=V*rms*((tau-delay)+expm1(-r*(tau-delay))/r)
    check(0<lower<=min(upper,zero_prices))
    print('delay %.2f, W lower %.8f, amplitude upper %.8f, zero-price upper %.8f'%(delay,lower,upper,zero_prices))
