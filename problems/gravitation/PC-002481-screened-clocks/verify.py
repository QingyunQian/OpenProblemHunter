"""Natural units for the field, then reduced atomic units for shifts."""
from math import pi,sqrt,exp
mp,me,M=938.272088e6,510998.95,2.435e27
alpha=1/137.035999
mr=mp*me/(mp+me)
R=1/197326980.4
beta=1e6
lam=1e-7
a0=1/(mr*alpha)
b=R/a0
f=beta*mp/(4*pi*M*R)
S=3*f/R**2
a=me/(mr*alpha**2)
print("R/a, bare surface field, aR/a0",b,f,a*b)
# Independent normalization and overlap integrals by closed moments
def moment(j,r):
    from math import factorial
    return factorial(j)/r**(j+1)
for p in (1,2):
    def avg(i):
        if p==1: return 4*moment(i+2,2)
        return (4*moment(i+2,1)-4*moment(i+3,1)+moment(i+4,1))/8
    assert abs(avg(0)-1)<1e-15 and abs(avg(-1)-1/p**2)<1e-15
    print("state",p,"<1/x>, <x>",avg(-1),avg(1))
total=0
for phi in [1e-8,2e-8]:
    eta=beta*phi/M
    m=sqrt(2*lam**5/phi**3)
    pc=sqrt(lam**5/(S+lam**5/phi**2))
    assert phi < (3/4)*S*R**2/12
    opt=eta*(10/3)*(a*b+.5)
    mix=eta*40*(1+a*b)*(1.5+b)
    hf=mix+2*eta
    total+=hf+opt
    print("ambient, core maximum (r<=R/2), screening fraction",phi,2*pc,phi/f)
    print("m_inf a0, field deficit fraction at a0",m*a0,b*exp(-m*(a0-R)))
    print("eta, optical bound, hyperfine mixed, total hf",eta,opt,mix,hf)
    assert 2*exp(2)*(5/6*(1+a*b)+.5)<20*(1+a*b)
print("differential fractional bound",total)
assert total<1.07e-27
print('using the magnetic interval across both media',total-2*beta*1e-8/M)
# Exact moments for monotone trial profiles s/eta = -exp(-k x).
# H(t) = int exp(-t x) F_b(x) dx. Compute t*H via F_b' without cancellation.
from math import factorial,fsum
def D(t):
    return fsum(3*(-t*b)**j/((3+j)*factorial(j)) for j in range(45))
for k in [0,1,10,1/b,2/b]:
    t=2+k
    contact=D(t)/D(2)
    curl=-k*D(t)/(t*D(2))
    direct=2*D(t)/(t*D(2))
    assert -exp(2*b)<=curl<=0 and 0<=direct<=1
    assert abs(contact+curl-direct)<2e-15
    print('k, contact, gradient, effective',k,contact,curl,direct)
