def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,log,exp
def coupling(u,g,b=0.):
    return b+u*u/(g*(1+u))-u/(g+u*log(50/sqrt(1+u)))
def tc(u,g,b=0.):
    k=coupling(u,g,b)
    return 1.13*sqrt(1+u)*exp(-1/k) if k>0 else 0.
for g in (1,2,3):
    lo,hi=0.,1.2
    for _ in range(60):
        mid=(lo+hi)/2
        if coupling(mid,g)>0:hi=mid
        else:lo=mid
    print("g",g,"threshold %.10f"%hi)
    check(abs(hi**2*log(50/sqrt(1+hi))-g)<1e-12)
    if g==2:check(.74180358<hi<.74180360)
    for j in range(1,1201):
        u=j/1000
        L=log(50/sqrt(1+u))
        k=coupling(u,g)
        check((k>0)==(u*u*L>g))
        if k>0:
            kp=(1-(1+u)**-2)/g-(g+u*u/(2*(1+u)))/(g+u*L)**2
            check(kp>(2*u-u**4/(2*g*(1+u)))/(g*(1+u)**2)>0)
            # Full 2x2 linearized gap determinant at l=1/k.
            mu=u/g
            lp=u*u/(g*(1+u))
            det=(1-(lp-mu)/k)*(1+mu*L)-mu**2*L/k
            check(abs(det*k)<1e-12)
    slope=.5-1/(g*.22**2)
    fd=(log(tc(1e-7,g,.22))-log(tc(0,g,.22)))/1e-7
    check(abs(fd-slope)<1.e-4)
    print("fixed attraction slope %.8f"%slope)
g=2
for u in (.03,.10,.3,.6,.9,1.2):
    print("u=%.2f mu=%.5f pole=%.9f Tc0=%.10g Tc_b=%.10g"%
        (u,u/g,u*u/(g*(1+u)),tc(u,g),tc(u,g,.22)))
check(4.3223e-11<tc(.9,g)<4.3225e-11 and tc(.3,g)==0.)
check(.0049651<tc(.1,g,.22)<.0049652<.0089946<tc(.03,g,.22)<.0089947)
for e,target in ((2,[4,0]),(1,[3.5,.5])):
 m=min(e+4,(5*e+4)/2)
 check([max(m-i*i*e,0) for i in (1,2)]==target and m<9*e)
 print(e,target)

from math import pi,cos,sin
for u in [.03,.10,.3,.9,1.2]:
    z=(1+u)/sqrt(1+2*u)
    check(abs(1+u*(1-z/sqrt(z*z-1)))<1e-11)
    pole=2*(z*z-1)**1.5/z
    steps=8192
    continuum=0.
    for i in range(steps):
        th=(i+.5)*pi/(2*steps)
        continuum+=u**2*cos(th)**2/((1+u)**2*cos(th)**2+u*u*sin(th)**2)/steps
    check(abs(pole+continuum-u*u/(1+u))<1.e-12)
    check(abs(pole/(pole+continuum)-2*u/(1+2*u))<1.e-11)
    print('u',u,'compressibility velocity %.6f pole %.6f isolated share %.6f'%(sqrt((1+u)/2),z,pole/(pole+continuum)))
