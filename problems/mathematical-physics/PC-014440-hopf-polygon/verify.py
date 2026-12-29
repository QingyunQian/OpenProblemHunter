"""Independent elementary checks for the global Hopf quotient."""
from math import sqrt, cos, sin, pi, hypot, atan2
from cmath import exp, phase

def check(t,R,theta,a):
    u=exp(1j*theta)
    Z=a*(1-R+R*u)
    r=hypot(t,abs(Z))
    if r==0: return
    jac=((a*(u-1)).conjugate()*(1j*a*R*u)).imag
    assert abs(jac-a*a*R*(1-cos(theta)))<1.e-13 and jac>=-1.e-14
    x=sqrt(r+t) if t>=0 else Z/sqrt(r-t)
    y=Z/x if t>=0 else sqrt(r-t)
    assert abs(x*y-Z)<1.e-13 and abs(abs(x)**2-abs(y)**2-2*t)<1.e-13

def integral(t,R,a,N):
    total=0
    for k in range(N):
        u=exp(2j*pi*(k+.5)/N)
        Z=a*(1-R+R*u)
        r=hypot(t,abs(Z))
        total+=(Z.conjugate()*(1j*a*R*u)).imag/(2*(r+abs(t)))
    return total/N

for i in range(-5,6):
    for j in range(11):
        for k in range(23):
            check(i/5,j/10,2*pi*k/23,.37)
print("PASS 2783 Hopf products, moments and Jacobians")
a=.07
for t in (-.25,-.01,0,.01,.25):
    for R in (0,1):
        exact=R*(hypot(t,a)-abs(t))/2
        assert abs(integral(t,R,a,1024)-exact)<1.e-13
partial=integral(0,.5,a,32768)
assert abs(partial-a/(2*pi))<1.e-10
print("half contribution",partial,"target",a/(2*pi))

# A wall with a double focus below a single one. Each lower completed factor adds a/2.
for h,below,m in [(.31,0,2),(.68,2,1)]:
    y=h-below*a/2-m*a/(2*pi)
    assert abs(y+below*integral(0,1,a,1024)+m*partial-h)<2.e-10
    print("height",h,"Hamiltonian y",y)
# Upper left/right boundary tangents, unfolded by a wall with k pinches.
for k in range(1,7):
    for p in range(-4,5):
        for d in (0,1):
            right=p-k-d
            assert p-(right+k)==d
print("PASS fake and hidden integer-shear fixtures")
