def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for z in [0j,.8+.4j,2+.01j,2.3+.2j,3j]:
    w=z*z
    chi=.5/(w-4)+.5/(w-6)
    K=5+1/(w-5)
    check(abs(w-1/chi-K)<1e-11)
    check(K.imag<=0)
for d in [4,6]:
    a=d**.5
    def pole(t):
        z=a
        for i in range(8):
            h=5-z*z
            z-=(h*h-1-1j*t*z**3*h)/(-4*z*h-1j*t*(3*z*z*h-2*z**4))
        return z
    t=1e-6
    check(abs(-2*pole(t).imag/t-d/2)<1e-7)
    print('gap squared',d,'width per unit dipole coefficient',F(d,2))

for a,c in ((5.,1.),(5.,2.),(9.,1.)):
    ratios=[]
    for sign in (-1,1):
        w=(a+sign*c)**.5
        # Implicit derivative of the scalar determinant for g(z)=i z^3.
        derivative=-4*w*(a-w*w)
        shift=1j*w**3*(a-w*w)/derivative
        ratios.append(-2*shift.imag)
    check(abs(ratios[1]/ratios[0]-(a+c)/(a-c))<1.e-13)
    print('chosen entries and width ratio',a,c,'%.6f'%(ratios[1]/ratios[0]))
