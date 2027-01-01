from math import sqrt,tanh,pi
Pf=1.58e-4
Vw=18e-6
RT=8.3144626*303.15
Lp=Pf*Vw/RT
mu=.8e-3
print("Lp",Lp)
for rad in (.15,.25,.5):
    a=rad*1e-6
    c=2*pi*a*Lp
    K=pi*a**4/(8*mu)
    length=sqrt(K/c)
    F=pi*8e-20/a
    print("shaft radius um",rad,"screening um",round(length*1e6,2),"bend alone pN",round(F*1e12,3))
    for l in (5,20,50):
        z=l*1e-6/length
        C=pi*a**2*1e-6/(sqrt(c*K)*tanh(z)*RT)
        print("shaft um",l,"mOsm/L for deficit speed 1 um/s",round(C,4))
