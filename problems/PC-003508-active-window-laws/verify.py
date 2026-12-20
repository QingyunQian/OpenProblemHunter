if not __debug__:
    raise SystemExit("Enable assertions")
from math import sin,cos,sqrt,log,asinh,sinh,cosh
# Independent direct integration in time for the nematic impulse
for q,g in [(.3,.2),(.1,.6),(.25,1)]:
    dt=.001
    from math import exp
    got=2*dt*sum((.5*q/g*exp(-q*q*t)*sin(q*g*t))**2 for t in ((i+.5)*dt for i in range(int(20/(q*q*dt)))))
    assert abs(got-.125/(q*q+g*g))<1e-8
# Integrate phi using mean[1/(a-b sin^2)]=1/sqrt(a(a-b)).
def avg(q):
    N=12000
    dt=asinh(1/q)/N
    ans=0
    for i in range(N):
        t=(i+.5)*dt
        y=q*sinh(t)
        a=q*q+1-y*y
        ans+=(sqrt(a/(q*q+y*y*(1-y*y)))-1)*q*cosh(t)*dt/8
    return ans
for q in (1e-3,1e-5,1e-7):
    slope=(avg(q/10)-avg(q))/log(10)
    print('angular slope %.5f'%slope)
    assert abs(slope-1/8)<.0001
