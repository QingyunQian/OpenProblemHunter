"""Moment and mean-curvature checks on the Euclidean unit ball."""
from fractions import Fraction as F
for l in range(21):
    assert 4*l-2*l*(l+1)==-2*l*(l-1)
    assert (4*l-2*l*(l+1)==0)==(l<2)
print("harmonic kernel l=0,1 and correction eigenvalues through l=20 OK")
# F=1+z/2. Solve with u=(1-r^2)/6 + z(1-r^2)/20.
# Volume normalized by pi, and angle averages normalized by 4*pi.
mass=F(4,3)
moment=F(2,15)
H0=4*(-2)*F(1,6)
H1=4*(-2)*F(1,20)
assert H0==-mass and H1/3==-moment
print("affine source mass/pi and z-moment/pi",mass,moment)
for p in (1,2,3,5):
    mean=F(int(p%2==0),p+1)
    dip=F(int(p%2==1),p+2)
    print("z power",p,"smooth coefficient",-(mean+dip)/2,"Shi-Tam coefficient",-mean/2)
assert -2*(-6)==12 and 4*(-2)*F(1,4)==-2
print("second-order scalar and boundary reserve coefficients",12,-2)
