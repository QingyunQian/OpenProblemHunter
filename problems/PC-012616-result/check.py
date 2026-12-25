def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp
for z in [1,2,3,4]:
    f=1/(1+1j*z);g=.4+.3j
    avg=sum(abs(f+s*g)**2 for s in [-1,1])/2
    check(abs(avg-abs(g)**2-abs(f)**2)<1e-14)
    for e in [.001,.01]:
        diff=exp(-e*abs(g)**2)-sum(exp(-e*abs(f+s*g)**2) for s in [-1,1])/2
        check(diff>0 and abs(diff/e-abs(f)**2)<2*e)
print("inclusive linear coefficient and eight coherent no-hit differences checked")

# SPDX-License-Identifier: Apache-2.0
"""Pull a receiver row through canonical shear matrices in time order."""
from math import cos,exp,sin
# Coordinates are F,A,B,R,Q,P and a constant. Commutators divided by i.
D=[[0.]*7 for _ in range(7)]
for i,j,w in ((0,1,.8),(2,3,1.2),(4,5,1.)):
    D[i][j]=w
    D[j][i]=-w
def pull(y,i,j,k):
    z=y[:]
    for n,a in enumerate(y):
        z[j]-=k*a*D[i][n]
        z[i]-=k*a*D[j][n]
    return z
def hit(mean,v,e):return .5*(1-exp(-2*e*e*v)*cos(2*e*mean))
for g,h in [(0.,0.),(0.,.4),(.6,0.),(.6,.4)]:
    s=.7
    r=[0.,0.,0.,1.,0.,0.,0.]
    y=pull(pull(pull(r,2,4,h),1,5,g),0,6,s)
    a=g*h*D[0][1]*D[2][3]*s
    want=[0.,-g*h*1.2,0.,1.,-1.2*h,0.,a]
    if max(abs(t-u)for t,u in zip(y,want))>1e-14:raise ArithmeticError
    v=sum(q*q for q in y[:-1])
    e=.15
    diff=hit(y[-1],v,e)-hit(0,v,e)
    if abs(diff-exp(-2*e*e*v)*sin(e*a)**2)>1e-13:raise ArithmeticError
    if (diff>0)!=(g*h!=0):raise ArithmeticError
    e=.0005
    mu=.45
    calibrated=(hit(a+mu,v,e)-hit(mu,v,e)-hit(a,v,e)+hit(0,v,e))/e**2
    if abs(calibrated-2*mu*a)>1e-6:raise ArithmeticError
    print('g,h',g,h,'shift %.8f, click contrast %.9f, calibrated coefficient %.7f'%(a,diff,calibrated))

for frac in (0,.25,.5,.75,1):
    g,h,s=.6,.4,.7
    r=[0.,0.,0.,1.,0.,0.,0.]
    y=pull(pull(pull(pull(r,1,5,g*(1-frac)),2,4,h),1,5,g*frac),0,6,s)
    shift=frac*g*h*.8*1.2*s
    want=[0.,-frac*g*h*1.2,0.,1.,-1.2*h,0.,shift]
    check(max(abs(xx-yy) for xx,yy in zip(y,want))<1.e-14)
    v=sum(t*t for t in y[:-1])
    diff=hit(y[-1],v,.15)-hit(0,v,.15)
    check(abs(diff-exp(-2*.15**2*v)*sin(.15*shift)**2)<1.e-14)
    check((diff==0)==(frac==0))
    print('fraction before B',frac,'shift %.8f click contrast %.9f'%(shift,diff))
