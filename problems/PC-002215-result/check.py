def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,log,exp
for u in (.03,.10,.3,.6,.9,1.2):
 o=sqrt(1+u)
 L=log(50/o)
 a=u*u/(1+u)
 k=a-u/(1+u*L)
 check((k>0)==(u*u*L>1))
 if k>0:check(1-(1+u)**-2-(1+u*u/(2*(1+u)))/(1+u*L)**2>0)
 def tc(x):return 1.13*o*exp(-1/x) if x>0 else 0
 print(u,round(a,7),round(tc(k),8),round(tc(k+.22),8))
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
