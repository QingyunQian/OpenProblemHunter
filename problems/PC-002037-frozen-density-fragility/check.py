from math import exp,log,log10
L=15; A=L*log(10)
out=[]
for r in (1.05,1.2,1.35,1.5):
    p=10*exp(-r)/(1+10*exp(-r)); lam=(1-1/r)/p
    if not 0<lam<1:raise ArithmeticError
    def y(z):
        a=10*exp(-r*z)
        return A*r*z*(1-lam*a/(1+a))/log(10)
    m=L*(1+r*(1-p)*(r-1))
    if abs(y(1)-L)>1e-10 or abs((y(1.000001)-y(.999999))/2e-6-m)>1e-6:raise ArithmeticError
    out.append((m,r/(r+4/3),-1/(r+4/3)))
    print("R, m, two scattering slopes",r,m,out[-1][1],-out[-1][2])
if not all(all(a<b for a,b in zip(x,y)) for x,y in zip(out,out[1:])):raise ArithmeticError

# Solve the covariance from the two stationarity equations for a harmonic bath.
for K in (.6,1.,4.):
    for G in (.2,.7,3.):
        B=4*G/3; M=K+B
        for Tg in (.8,1.1):
            vhh=Tg*M/(K*B); veh=Tg/K; vee=Tg/K
            for a,b in [(M*vee-B*veh,Tg),(M*veh-B*vhh,0),(B*(vhh-veh),Tg)]:
                if abs(a-b)>2e-12:raise ArithmeticError
            frozen=(B/M)**2*vhh
            if abs(frozen-(vee-Tg/M))>1e-12:raise ArithmeticError
            if abs(Tg/(M*frozen)-.75*K/G)>1e-12:raise ArithmeticError
print("18 Gibbs covariance, freeze and slope tests passed")
