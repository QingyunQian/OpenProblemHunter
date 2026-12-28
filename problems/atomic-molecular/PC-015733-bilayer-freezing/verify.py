"""Large-h checks in units hbar = D = m = 1. No external packages."""
from math import pi,exp,sqrt,cos

def energy(h, left, right):
    n1,c1 = left
    n2,c2 = right
    acc = 0.
    for i in range(16000):
        step = 24/16000
        x = (i+.5)*step
        q = x/h
        b = sqrt(n1*n2)*2*pi*q*exp(-x)
        # Product of the two eigenvelocities
        prod = sqrt((c1*c2)**2-b*b)
        vel = sqrt(c1*c1+c2*c2+2*prod)
        # Exact difference between the sum of velocities and unperturbed sum
        delta = -2*b*b/((prod+c1*c2)*(vel+c1+c2))
        acc += (step/h)*q*q*delta/(4*pi)
    return -acc*h**5

def coeff(A,B):
    n,c=A
    m,d=B
    return 3*pi*n*m/(8*c*d*(c+d))

L,S=(1.,1.45),(1.04,1.9)
for a,b in ((L,L),(S,S),(L,S)):
    err = 1.
    target=coeff(a,b)
    for h in (3,6,12,24,48,96):
        c=energy(h,a,b)
        assert abs(c/target-1)<err
        err=abs(c/target-1)
    print("branches",a,b,"analytic %.10f h96 %.10f rel %.4g"%(target,c,err))
    assert err<2e-5
gap=(coeff(L,L)+coeff(S,S))/2-coeff(L,S)
assert gap>0
print("mixed excess %.9f"%gap)

# Compute reciprocal lattice sum for two sharp triangular layers.
def E(s,t,h,width):
    a=sqrt(2/sqrt(3))
    G=4*pi/(sqrt(3)*a)
    return sum(2*pi*q*exp(-q*h)*cos(2*pi*(m*s+n*t))
               for m in range(-width,width+1) for n in range(-width,width+1)
               for q in [G*sqrt(m*m+n*n-m*n)])
for h in (1.,2.,3.):
    val=E(1/3,1/3,h,12)
    assert abs(val/E(1/3,1/3,h,8)-1)<1.e-10
    lowest=min((E(i/18,j/18,h,7),i,j) for i in range(18) for j in range(18))
    assert lowest[1:] in ((6,6),(12,12))
    print("h",h,"hollow %.9g bridge %.9g AA %.9g"%(val,E(.5,0,h,12),E(0,0,h,12)))
