for theta,d in ((0,0),(.15,.4)):
    mu,k,rho=.3,.5,.4
    a=1-mu*(1+k-theta);b=mu*(1-rho)
    S=1;V=.04/(1-d*d)
    C=b*d*V/(1-a*d);U=(b*b*V+2*a*b*C+.01)/(1-a*a)
    B=(1.2*S+theta*U+C)/(S+U)
    if B<=1:raise ArithmeticError
    z,w=U,C
    print("level",B)
    for h in range(1,11):
        z,w=a*z+b*w,d*w
        J=sum(a**(h-1-j)*d**j for j in range(h))
        D=(theta*(a**h-1)*U+(theta*b*J+d**h-1)*C)/(S+U)
        if abs(D-(theta*(z-U)+w-C)/(S+U))>1e-12:raise ArithmeticError
        if not theta and D!=0:raise ArithmeticError
        if h in (1,5,10):print("growth",h,D)

from fractions import Fraction as Fr
def deviations(kappa):
    th,b,d=Fr(1,2),Fr(1,2),-Fr(1,2)
    a=th-kappa
    V=Fr(3,4)/(1-d*d)
    C=b*d*V/(1-a*d)
    U=(b*b*V+2*a*b*C+Fr(3,14))/(1-a*a)
    x,y=U,C
    slopes=[]
    for h in range(1,41):
        x,y=a*x+b*y,d*y
        slopes.append((th*(x-U)+y-C)/(4+U))
    return (5+th*U+C)/(4+U),slopes
base,slopes=deviations(Fr(3,4))
if base!=Fr(35,32) or any(slopes):raise ArithmeticError
for kappa in (Fr(2,3),Fr(4,5)):
    if not any(deviations(kappa)[1]):raise ArithmeticError
print("nonzero elasticity level slope",base,"40 exact zero slopes and two broken balances")
