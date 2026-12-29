from math import sqrt
for b in (0., .25):
    last = 0.
    for j in (1, 2, 4, 8, 12, 16):
        x=10.**(-j)
        C=x**(-b)
        s=(1-x)/3
        rho8=3*(1/x+1)/C**2
        assert rho8>last
        last=rho8
        M0=C*s*sqrt(s)
        assert abs(M0*x**b-s**1.5)<1e-14
        print('b, x, 8pi rho_c, M/(1+q)', b, x, rho8, M0)
