"""Independent rational checks of identities in the two comparison arguments."""
from fractions import Fraction as F

def require(v):
    if not v:
        raise ArithmeticError("failed exact comparison")

def ground(z):
    # Compute the logarithmic derivative directly in r. Write g'/g=l/r.
    # Then (D_b^op g)/g=V b-(l^2 b+r(b l)')/r^2.
    w=1+2*z
    y=1+z/4
    b=F(1,4)+z/(2*y)
    bz=1/(2*y**2)
    bzz=-1/(4*y**3)
    rz=-2*z*(1-z)  # r dz/dr
    ell=z+F(5,2)*z*(1-z)/w
    ellz=1+F(5,2)*((1-2*z)*w-2*z*(1-z))/w**2
    r2=(1-z)/z
    d=(z*b-ell**2*b-rz*(bz*ell+b*ellz))/r2
    lapb=bzz*4*z**3*(1-z)+bz*4*z*z*(1-2*z)
    val=(d-lapb/2-z*z)*1024*w*w*y**3/(z*z)
    require(val==192*z+784*z*z+2244*z**3-1953*z**4-127*z**5)
    require(val>0 and 0<=2*(b-F(1,4))<=z)

def higher(x,m):
    q=1-x*x
    # U=1/4+((mp+1)^2-1/4)/(p^2-1), differentiate in p
    p=1/x
    h=(m*p+1)**2-F(1,4)
    U=F(1,4)+h/(p*p-1)
    Up=(2*m*(m*p+1)*(p*p-1)-2*p*h)/(p*p-1)**2
    # x' p' = -q
    require(2*x**3*U+q*Up==-x**3-2*m*x*x)
    require(U-q/4>=m*m)
    v=m+x+m*x*x/2
    require(q*(U-9*q/4-v*v+2)==2*x*x+m*x**3+(3*m*m-5)*x**4/4+m*x**5+m*m*x**6/4)
    require(v*v-2>=(v-F(6,5*m))**2)
    # under u=sqrt(p)v the derivative cross term is -(y^3)'/2
    a=q*q/4-F(3,2)*q*x*x-F(1,4)-m*x+x*x*(m*m+2*m*x+m*m*x*x-F(12,5))
    rem=a-(m*m*x*x+m*(2*x**3-x))
    require(rem==(m*m+F(7,4))*x**4-F(22,5)*x*x)
    require(rem+F(121,25*m*m)==(m*x*x-F(11,5*m))**2+F(7,4)*x**4)
    if m>=3:
        # Stronger than the old large-m coefficient 1/(3 sqrt(3) m (m^2+1/4)).
        require(27*m*m*(m*m+F(1,4))**2*F(121,50*m**6)**2<1)

for i in range(1,100):
    ground(F(i,100))
    for m in [2,3,4,5,8,21,100,10000]:
        higher(F(i,100),m)
print("zero-sector radial logarithmic derivative and multiplier: 99 exact checks")
print("hyperbolic potential, comparison and completed squares: 792 exact checks")
print("global squared comparison factor",F(3,2))
for m in [3,5,10,50]:
    print("m",m,"squared comparison excess",F(121,50*m**6))
