"""Directed integer verification of the low-v correction and terminal comparison.
Run python3 -IB check.py by shi_schedule.txt. An optional argument changes the
mesh denominator, which must be a multiple of 100000.
"""
from math import isqrt, tanh, sqrt, exp
import sys

S = 10**17
E = 10000
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
assert N % 100000 == 0 and __debug__
num, den = 153355, 1000000
cut = 196301 * N // 100000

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


from functools import cache

@cache
def price(j):
    # Enclose the entire cell from j/N through (j+step)/N.
    step=N//4000
    i=j+step
    z,a,b,c=data(j)
    Z,A,B,Ch=data(i)
    Z+=1
    A+=E
    B+=1
    T=a*b//S
    U=up(A*B,S)
    d=max(0,T-Ch-E)
    e=U-c
    lam=(S+z)//2
    Lam=up(S+Z,2)
    high=up(2*(L+E-lam*d//S)*U,U+d)
    low=2*(L-Lam*e//S-1)*T//(T+e)
    X0=(S-Z)*T//S
    X1=up((S-z)*U,S)
    assert low>X1
    F=X0*S//(high-X0)
    Fhi=up(X1*S,low-X1)
    x=z-Fhi
    assert F>0 and x>0
    k=up(2*B*B*(Lam-x),F*S)
    kappa=S+z*z//S-k
    assert kappa>0

    q=up(i*i*S,N*N)
    r=up(i**3*S,N**3)
    rf=up(q*q,S)
    root=isqrt(r*S)
    M=up(67*(r+S)*S,200*root)
    Mf=3*S//100
    c0=up(12*q*S,q+3*S)
    c1=up(12*(q*q-q*S+S*S),q+3*S)
    c1+=up(6*M*r*r,(S+r)*S)+up(6*Mf*rf*rf,(S+rf)*S)
    base=c0+up(c1,3)

    # Certify a lower bound on the normalized quadratic remainder.
    # The vertex coordinate s varies within [(h-1)/100,h/100].
    best=S//10
    for h in range(1,301):
        qnum=300-h
        qden=300+h
        w=0
        for n in range(4):
            den=12*(2*n+1)
            num=2*(3*n*n+3*n+1)
            u=(qnum*den+num*(qden-qnum))*S//(qden*den)
            Uq=u+1
            m=max(0,S-3*Z,3*z-S)
            # Lower bound D0'' at the weighted mean on this quarter.
            term=2*S*S//(S+Uq)
            term+=m*m*S//(2*(2*S*S+(3*Z-S)*(Uq if 3*Z>S else u)))
            term+=3*(S+z)**2*S//(2*(2*S*S-(S+z)*u))
            term-=up(3*k*S**4,S**4-B*B*Uq*Uq)
            w+=(2*n+1)*term
        W=200*F*w//(3*(300+h)*32*S)
        assert W>0
        # After dividing by B*s the remaining cost is bounded by
        # min(base+c1*t, cap) with t in [0,2/3].
        if h==1:
            cap=base+c1
        else:
            tot=99+h
            a1=up(9*(S+Z)*tot,8*(h-1))
            a2=up(8*S*tot,5*(h-1))
            cap=up(100*(8*Z+min(8*S,a1)+up(min(6*S,a2)*(M+Mf),S)),h-1)
        best=min(best,W*S//min(base,cap))
        if cap>base:
            t=min(2*S//3,(cap-base)*S//c1)
            cost=min(cap,base+up(2*c1,3))
            best=min(best,(W+100*F*kappa*t//(h*S*S))*S//cost)
    assert 0<best<S//10
    return best

def correction(i,z,Z,a,A,b,B,T,U,d,e,F,Fhi):
    X=Z-F
    assert z>Fhi and F>0
    H=price(i-i%(N//4000))
    delta=8*z*H//(3*X)
    rootlower=isqrt(i*S*S//N)
    vpower=i*i*rootlower*isqrt(rootlower*S)//(N*N*S)
    maxdelta=29*a*(vpower-S)//(20*(vpower+S))-U
    assert maxdelta>0
    return min(maxdelta,delta)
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
alpha=8*S//10**7
assert m-P-J>alpha and d-2*P-3*J>2*alpha
assert m-alpha>523953*S//10**6 and 2*m-S>alpha
