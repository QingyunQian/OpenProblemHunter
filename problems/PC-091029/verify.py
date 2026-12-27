"""PC-91029. Outward rational comparisons, standard library, no optimizer."""
from fractions import Fraction as R

def check(b):
    if not b:
        raise ArithmeticError('failed strict comparison')

def exp_interval(x):
    x = R(x)
    if x < 0:
        a, b = exp_interval(-x)
        return 1/b, 1/a
    v = s = R(1)
    for k in range(1, 81):
        v = v*x/k
        s += v
    check(x < 82)
    return s, s+v*x/81/(1-x/82)

def lo(x):
    return exp_interval(x)[0]

def hi(x):
    return exp_interval(x)[1]

for size, s, limit in [(6, '3.13', '1.45'), (8, '3.334', '1.78')]:
    t = R(s)
    check((t-2)*lo(t) > (size-1)*(t+2))
    check(t*t/4-1 < R(limit))

def capacity(a, b):
    # q=exp(-t), N=36q^3+48q^4+12q^7
    def both(t, q, u):
        return t*t*(36*q**3+48*q**4+12*q**7)/(1+4*u**3+3*u**4)**2
    l, h = lo(-b), hi(-a)
    return both(a, l, h), both(b, h, l)

check(capacity(R(1), R(1))[0] > R('1.70'))
a, b = R('1.64'), R('1.67')
check(a*a < R('2.70') and b*b > R('2.78'))
U = 2*b/lo(1)+4/lo(2)
check(U < R('1.78') and U*hi(-1-a) < R('.13'))
for t, sign in [(R('.58'), -1), (R('.7'), 1)]:
    d = a if sign < 0 else b
    check(sign*lo(t)*((1+t)**2-d*d) > R('.13'))
check(2*R('.64')*lo('.64') > 6/lo(1))
check(R('.64')*lo('.64')+R('.58')*lo('.58') > 6/lo(1))
check(1+b*b > (b+R('.25'))**2)
t = R('.25')
check(t*(2*b+t)*hi(-t) < R('.71'))
check(R('3.45')*(2*a+R('3.45'))*lo('-3.45') > R('.73'))
check(t*(2*a+t)*lo(-t) > R('.68'))
w = R('.175')
check(w*(2*b-w)*hi(w) < R('.67'))
w = R('.60')
check(w*(2*a-w)*lo(w) > U)
check(4*hi('-.8')/3+16*hi('-3.2')/3 < 1)
print("dimension, root separation, product constraint and concavity margins OK")

def sign(t):
    # Numerator of C'(t)/t after multiplication by Z^3
    l, h = exp_interval(-t)
    def terms(q):
        z = 1+4*q**3+3*q**4
        n = 36*q**3+48*q**4+12*q**7
        m = 108*q**3+192*q**4+84*q**7
        return 2*n*(z+t*(12*q**3+12*q**4)), t*z*m
    p, m = terms(l)
    P, M = terms(h)
    if p > M:
        return 1
    if P < m:
        return -1
    raise ArithmeticError('increase precision')

l, h = R('.8'), R('1.15')
check(sign(l) == 1 and sign(h) == -1)
for _ in range(45):
    m = (l+h)/2
    if sign(m) > 0:
        l = m
    else:
        h = m
u, v = capacity(l, h)
def outward(x, y):
    scale = 10**12
    return (int(x*scale), int(y*scale)+1)
print("10^12 times h=J enclosed by", outward(l/2, h/2))
print("10^12 times optimal C enclosed by", outward(u, v))
