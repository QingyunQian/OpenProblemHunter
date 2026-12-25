# SPDX-License-Identifier: Apache-2.0
from math import sin,sqrt,pi
v=.0012
def free(t):return sqrt(.5+(sin(4*t)-sin(2*t))/(4*t))
def lower(t):return free(t)-2*v*(1+sqrt(7/3)*t)
for m in [1,4,8,16]:
    t=m*pi
    if abs(free(t)-sqrt(.5))>1e-12 or lower(t)<=.5:raise ArithmeticError
    print('t/pi',m,'free RMS %.8f lower %.8f'%(free(t),lower(t)))
# Explicit weighted-gap expansion for a finite real multitone signal.
from cmath import exp
a={1.:.5,-1.:.5,.994:.02,-.994:.02}
for t in [10.,100.,10000.]:
    def K(w):return (exp(2j*w*t)-exp(1j*w*t))/(1j*w*t) if w else 1
    R=sum(u*z*K(p-q)for p,u in a.items()for q,z in a.items())
    B=sum(abs(u*z)*(min(1,2/(t*abs(p-q))) if p!=q else 1)for p,u in a.items()for q,z in a.items())
    if abs(R.imag)>1e-10 or R.real>B+1e-10:raise ArithmeticError
    print('t',t,'RMS squared %.8f envelope %.8f'%(R.real,B))
