"""PC-010279, exact certificate for the full sphere. Python standard library."""
from fractions import Fraction as F

q=F(691,1000)
s=F(83,100)
eta=F(988,1000)
c=F(923,1000)
w=F(955,1000)
w3=w*c**3/27
goal=F(475,1000)
lo=F(333,106)
hi=F(355,113)

def arctan(x,n):
    return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n+1))

def cosbounds(x):
    # x in [0,1.4]. Consecutive partial sums, ending at x^8 and x^10.
    assert 0<=x<=F(14,10)
    t=x*x
    upper=1-t/2+t*t/24-t**3/720+t**4/40320
    return upper-t**5/3628800,upper

def cheb3(x):
    return 4*x**3-3*x

def verify(n=4096):
    # Machin's identity and alternating sums.
    assert lo<16*arctan(F(1,5),5)-4*arctan(F(1,239),2)
    assert hi>16*arctan(F(1,5),6)-4*arctan(F(1,239),3)
    maxR=maxT=F(0)
    for i in range(n):
        a,b=F(i,n),F(i+1,n)
        L=cosbounds(hi*q*b/2)[0]
        U=cosbounds(lo*q*a/2)[1]
        J=cosbounds(hi*s*b/2)[0]
        assert L>0 and J>0
        R=eta**2*(1-a*a)/L**2
        # Bound the squared third Fourier coefficient of the phase law.
        H=R*max(0,4*R-3)**2
        Z=1 if L<=F(1,2)<=U else max(abs(cheb3(L)),abs(cheb3(U)))
        maxR=max(maxR,R)
        maxT=max(maxT,Z**2*H/(c*J)**2)
    print("intervals",n,"upper bounds (ceilings in millionths)",
          *[-((-x*10**6)//1) for x in [maxR,maxT]])
    assert maxR<1 and maxT<1
    # Omitted odd terms form a decreasing sum with spacing two.
    S=sum(F(1,k**3) for k in range(3,102,2))+F(1,4*101**2)
    assert S<F(52,1000)
    budget=w+w3+(w*(S-F(1,27))+w3*S)/(1-S)
    P=w*q*q+w3*s*s
    T=w*eta**3*16/hi**3
    print("mass upper (ceiling in millionths)",-((-budget*10**6)//1))
    print("pair, triple lower (floors in millionths)",P*10**6//1,T*10**6//1)
    assert budget<1 and min(P,T)>goal
    print("PASS")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    verify()
