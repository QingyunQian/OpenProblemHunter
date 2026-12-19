from math import log,exp
A=10
def bulk(R,j):
    x=A/R
    # S=1 then A/y
    return R*(1-(1-x)**(j+1))/(j+1)+A*(-log(x)-j*(1-x)+(1-x*x)/2*(j==2))
def solve(j,z):
    a,b=100.,5000.
    for _ in range(60):
        m=(a+b)/2
        if m*bulk(m,j)*exp(z)<50000: a=m
        else: b=m
    return m
for j in [1,2]:
    R=1200
    n=80000
    def U(y): return y if y<A else A*(1+log(y/A))
    v=sum(U(R*(i+.5)/n)*j*(1-(i+.5)/n)**(j-1)/n for i in range(n))
    if abs(v-bulk(R,j))>1e-5: raise ArithmeticError
    d=2*log(solve(j,-.02)/solve(j,.02))
    if not 0<d<=.08: raise ArithmeticError
    print("j",j,"bulk %.8f log friction difference %.8f"%(v,d))

for ratio in (1.,1.01,1.1,2.,10.):
    lo,hi=0.,1.
    for _ in range(55):
        x=(lo+hi)/2
        if (1+x)**1.5/(1-x)**2<ratio:lo=x
        else:hi=x
    if abs((1+hi)**1.5/(1-hi)**2-ratio)>1e-11:raise ArithmeticError
    target=(ratio-1)/(ratio+1)
    if abs(max(abs(2*z/(1+ratio)-1) for z in (1,ratio))-target)>1e-13:raise ArithmeticError
    print("spread, envelope tolerance, corrected tolerance",ratio,hi,target)
