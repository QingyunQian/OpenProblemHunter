# SPDX-License-Identifier: Apache-2.0
# Two orthogonal Fock modes, h=c*f+sqrt(1-c*c)*g, with g in its vacuum.
from math import sqrt,exp,factorial
def variance(t,c,flip):
    psi=[exp(-t*t/2)*(1j*t)**n/sqrt(factorial(n))*(-1 if flip and n==2 else 1)for n in range(30)]
    q=[0j]*31
    for n,a in enumerate(psi):
        if n:q[n-1]+=c*sqrt(n/2)*a
        q[n+1]+=c*sqrt((n+1)/2)*a
    return sum(abs(x)**2 for x in q)+(1-c*c)*sum(abs(x)**2 for x in psi)/2
for c in (.3,.7):
    for t in (.2,.05,.01,.002):
        a,b=variance(t,c,False),variance(t,c,True)
        # 0-2 and 2-4 interference give the exact difference.
        gap=c*c*exp(-t*t)*(2*t*t+t**6)
        if abs(a-.5)>1e-12 or abs(b-a-gap)>1e-12:raise ArithmeticError
        print('c',c,'t',t,'gap / t^2 %.8f, limit %.8f'%((b-a)/t**2,2*c*c))
