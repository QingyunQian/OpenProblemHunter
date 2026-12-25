def check(value):
    if not value: raise ArithmeticError("test failed")

from math import comb,log,sqrt,tanh,cosh
p=.8
def calc(R,T):
    m=2*R+2
    l=tanh(1/T)
    q=q2=z=z2=0
    for n in range(2,m+1):
        w=comb(m,n)*p**n*(1-p)**(m-n)
        u=n*(n-1)/(m*(m-1))
        H=sum(comb(R,j)*comb(R,n-2-j)*l**j for j in range(max(0,n-2-R),min(R,n-2)+1))/comb(m-2,n-2)
        for a in (1,-1):
            D=1+a*l**(n+1)
            E=u*l*(1+l)*H*(1+a)/(2*D)
            B=u*(1+l)*(1+a*l**n)/(2*D)
            q+=w*D*E**2/2
            q2+=w*D*B**2/2
        z+=w*u*u
        z2+=w*u**2*(1-u)**2
    check(abs(z-p**4-4*p**3*(1-p)/m-2*p**2*(1-p)**2/(m*(m-1)))<1e-12)
    return q,sqrt(q2-q*q),z-p**4,sqrt(z2)
for T in (1,.75,.5):
    l=tanh(1/T)
    t=1-p+p*l
    W=(t+sqrt(1-p+p*l*l))/2
    check(-T*(log(2*cosh(1/T))-(p*log(p)+(1-p)*log(1-p))/p)>-2)
    print('T',T,'lengths %.5f %.5f'%(-1/log(t),-1/(2*log(W))))
    for R in [1,4,12,32]:
        print(R,*['%.7g'%q for q in calc(R,T)])
