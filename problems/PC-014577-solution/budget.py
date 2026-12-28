# SPDX-License-Identifier: Apache-2.0
"""Conservative two-line example including charge calibration."""
from math import pi, erfc, sqrt, ceil

wc, wn = [4*pi*v/92 for v in (.60,.35)]
def blocks(ell,omega,noise):
    var=.1**2*18/ell**2*sum(x**-2 for x in omega)
    return 4*ceil((4.5/noise)**2*var/4)

n0=blocks(.1,[wc],.01)
n1=blocks(.25,[wc,wn],.012)
pilot=(3/sqrt(2)+1)*.012/(.25-.012)
assert pilot<.16
r=.125
e=.015
delta=e*(1+r**2+2*r*3/sqrt(2))+(e*(3/sqrt(2)+r))**2/(.25-e)
assert 6*delta+.05<.25
risk=(5*3*4+3*4)*erfc(4.5/sqrt(2))
print('pilot blocks, preparations',n0,5*3*17*5*n0)
print('final blocks, preparations',n1,3*2*17*5*n1)
print('combined preparations',5*3*17*5*n0+3*2*17*5*n1)
print('pilot relative residual, W error, main half width, noise risk',pilot,delta,6*delta+.05,risk)
