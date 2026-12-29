"""Directed terminal check. Feed the signed cells from ./strong on stdin.

The low-v controls and roundings follow Shi's round 27 and round 30, as
implemented in Qian's earlier quadratic-remainder/check.py.
"""
from math import isqrt, tanh, sqrt, exp
from fractions import Fraction
import sys

S = 10**17
E = 10000
N = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
assert N % 10000 == 0 and __debug__
num, den = 153430, 1000000
cut = 19559 * N // 10000

def up(a,b):
    return -(-a//b)

def log_part(n,d):
    assert d <= n <= 2*d
    t = (n-d)*S//(n+d)
    t2 = t*t//S
    z = t
    val = 0
    for j in range(1,42,2):
        val += z//j
        z = z*t2//S
    return 2*val

L = log_part(2,1)
assert 18*S < 8*43*3**43
L0=2*sum(Fraction(1,k*3**k) for k in range(1,31,2))
assert 693147180559 < 10**12*L0 < 10**12*(L0+Fraction(18,8*31*3**31)) < 693147180560

def log(n,d):
    k=0
    while n>2*d:
        k+=1
        d*=2
    assert k<=7
    return log_part(n,d)+k*L

def survival(t):
    if t==0:
        return S
    r=t/S
    u=sqrt(r*(1+r))
    for _ in range(6):
        g=tanh(u)
        u-=(u*g-r)/(g+u*(1-g*g))
    j=max(S,int(exp(u)*S)-10**8)
    assert (log(j,S)+E)*(j*j-S*S)<=t*(j*j+S*S)
    return up(2*j*S*S,j*j+S*S)

def data(i):
    v=i*i
    n=N*N
    z=(v-n)*S//(v+3*n)
    a=log(i,N)
    if i>cut:
        return z,a
    b=(v-n)*S//(v+n)
    ch=log(v+n,2*i*N)
    return z,a,b,ch

def probability(i,l,h):
    z,a=l[:2]
    Z,A=h[:2]
    Z+=1
    A+=E
    if i>=cut:
        t=a+ds[5*(i//(N//200))]
        return 3*z,Z,survival(t)
    b,c=l[2:]
    B,C=h[2:]
    B+=1
    T=a*b//S
    U=up(A*B,S)
    d=max(0,T-C-E)
    e=U-c
    lam=(S+z)//2
    Lam=up(S+Z,2)
    if 100*i>=194*N:
        t=83*log(183,17)//200
        gamma=2*t-up(log(10000,3111)+E,2)
        G=gamma+3*E
        lo=L+z*a//S
        hi=L+E+up(Z*A,S)
        assert gamma>hi
        lower=(lam*(T+d)-Z*hi)//(G-lo)
        upper=up(Lam*(U+e)-z*lo,gamma-hi)
        assert 0<lower<=upper<z
        return 2*z+lower,upper,isqrt(3111*S*S//10000)+1
    assert 1000*B<=610*S
    h0=S//50 if 100*i<128*N else 0
    p0=up(A*S,A+b*S*S//(S*S-b*b))
    high=up(2*(L+E-lam*d//S+up(h0*(S+p0),S))*U,U+d)
    X0=(S-Z)*T//S
    assert high>X0
    F=min(z,X0*S//(high-X0))
    assert 0<=F<=z
    if h0:
        assert F<z or i==N
        r=survival(T+h0*F//(Z-F))
    else:
        r=up(2*i*N*S,i*i+N*N)
    return 3*z-F,Z-F,r

values=[tuple(map(int,line.split())) for line in sys.stdin if line.strip()]
assert [i for i,delta in values]==list(range(1950,4070,5))
assert all(12*10**9<=delta<=35*10**9 for i,delta in values)
ds={i:delta*10**5 for i,delta in values}
end=isqrt(3*(den-num)*N*N//num)
assert 406*N//100<end<407*N//100
assert 400*4*4*407*100**3>64*(407**2+3*100**2)**2
P=S
J=0
left=data(N)
print('p',num,den,'grid',N,'scale',S,flush=True)
for i in range(N,end+1):
    right=data(i+1)
    h,x,r=probability(i,left,right)
    if i<end:
        rate=h//(2*i+2)
        P=up(P*S,S+rate)
        J=up(J*S,S+rate)
    J+=up(x*r,2*i*S)
    left=right
    if i+1 in (128*N//100,194*N//100,cut,3*N):
        print('through',i+1,'plane',P,'line',J,flush=True)

def entropy(x,y):
    return up(x*(log(y,x)+E)*S,y*L)

m=S-entropy(2*num,3*den)-entropy(3*den-2*num,3*den)
d=2*S-entropy(den-num,den)-3*entropy(num,3*den)
print('plane',P,'line',J,'margins',m-P-J,d-2*P-3*J,flush=True)
assert J<91*S//1000 and P+3*J<71*S//100
alpha=6*S//1000000
assert m-P-J>alpha and d-2*P-3*J>2*alpha
assert m-alpha>52379*S//100000 and 2*m-S>alpha
