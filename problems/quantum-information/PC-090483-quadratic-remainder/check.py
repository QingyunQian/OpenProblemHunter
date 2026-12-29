"""Directed integer verification of the low-v correction and terminal comparison.
Run python3 -IB check.py by shi_schedule.txt. An optional argument changes the
mesh denominator, which must be a multiple of 100000.
"""
from math import isqrt, tanh, sqrt, exp
import sys

S = 10**17
E = 10000
N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000000
assert N % 100000 == 0 and __debug__
num, den = 153353, 1000000
cut = 196316 * N // 100000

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
    # The floating estimate is accepted only with the integer inequality below.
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

def correction(i,z,Z,a,A,b,B,T,U,d,e,F,Fhi):
    # Compute a uniform increment over this cell for the exact H=0 switch.
    x=z-Fhi
    X=Z-F
    assert 0<x<=X and F>0
    # Lower bound F * A(0). Noise information is ln(1-z)+(1+3z)a/2.
    info=up((S+3*Z)*A,2*S)-log(S,S-z)
    slack=12*((S+z)//2-X)*d//S-up(4*Fhi*(L+E+info),S)
    assert slack>0
    q=up((i+1)**2*S,N*N)
    r=up((i+1)**3*S,N**3)
    rf=up(q*q,S)
    root=isqrt(r*S)
    M=up(67*(r+S)*S,200*root)
    Mf=3*S//100
    C=up(12*(q*q+S*S),q+3*S)
    C+=up(6*M*r*r,(S+r)*S)+up(6*Mf*rf*rf,(S+rf)*S)
    s=up((8*(S+Z)+6*(M+Mf))*S,C)
    assert s<3*S
    H=slack*(15*S-s)*S*S//(3*C*(3*S+s)**2)
    assert 0<H<S//10
    delta=8*z*H//(3*X)
    # Birth u satisfies u*tanh(u)=T+delta and u < 1.45 ln v.
    rootlower=isqrt(i*S*S//N)
    vpower=i*i*rootlower//(N*N)
    assert (U+delta)*20*(vpower+S)<29*a*(vpower-S)
    return delta

def probability(i,l,h):
    z,a=l[:2]
    Z,A=h[:2]
    Z+=1
    A+=E
    if i>=cut:
        t=a+ds[i//(N//1000)]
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
        # x is the finite jump from Shi's equal-tail vertex certificate.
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
    # C0 = 2*(ln 2 - lambda*d + h0*(1+p0))/(1+d/T).
    p0=up(A*S,A+b*S*S//(S*S-b*b))
    high=up(2*(L+E-lam*d//S+up(h0*(S+p0),S))*U,U+d)
    X0=(S-Z)*T//S
    assert high>X0
    F=min(z,X0*S//(high-X0))
    assert 0<=F<=z
    extra=0
    if h0:
        assert F<z or i==N
        extra=h0*F//(Z-F)
    if 130*N<=100*i<190*N:
        low=2*(L-Lam*e//S-1)*T//(T+e)
        X1=up((S-z)*U,S)
        assert low>X1
        Fhi=up(X1*S,low-X1)
        extra=correction(i,z,Z,a,A,b,B,T,U,d,e,F,Fhi)
        hazard=3*z-Fhi
    else:
        hazard=3*z-F
    assert hazard>0 or i==N
    if extra:
        r=survival(T+extra)
    else:
        r=up(2*i*N*S,i*i+N*N)
    return hazard,Z-F,r

with open('shi_schedule.txt',encoding='ascii') as f:
    values=[tuple(map(int,line.split())) for line in f if line.strip()]
assert [i for i,u,n in values]==list(range(1963,4070))
assert all(14*10**13<=u<=3*10**14 for i,u,n in values)
ds={i:u*10 for i,u,n in values}
end=isqrt(3*(den-num)*N*N//num)
assert 406*N//100<end<407*N//100
assert 406*N//100<end and cut>=1963*N//1000
# t<=ln(v)+.03 at strong births, so u/ln(v) <=1.45.
a=log(1963,1000)
square_root=isqrt(1963*S*S//1000)
coef=1963**2*square_root*isqrt(square_root*S)//(1000000*S)
assert 29*a*(coef-S)>20*(a+E+3*S//100)*(coef+S)
assert log(183,17)+E<36*log(194,100)//10
assert 400*4*4*407*100**3>64*(407**2+3*100**2)**2
P=S
J=0
left=data(N)
print('p',num,den,'grid',N,'scale',S,flush=True)
for i in range(N,end+1):
    right=data(i+1)
    h,x,r=probability(i,left,right)
    if i<end:
        # e^(-hcell) <= 1/(1+hcell)
        rate=h//(2*i+2)
        P=up(P*S,S+rate)
        J=up(J*S,S+rate)
    J+=up(x*r,2*i*S)
    left=right
    if i+1 in (13*N//10,19*N//10,cut,3*N):
        print('through',i+1,'plane',P,'line',J,flush=True)

def entropy(x,y):
    return up(x*(log(y,x)+E)*S,y*L)

m=S-entropy(2*num,3*den)-entropy(3*den-2*num,3*den)
d=2*S-entropy(den-num,den)-3*entropy(num,3*den)
print('plane',P,'line',J,'margins',m-P-J,d-2*P-3*J,flush=True)
assert J<91*S//1000 and P+3*J<71*S//100
assert m-P-J>S//10**8 and d-2*P-3*J>2*S//10**8
