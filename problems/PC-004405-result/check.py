def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt, isclose
for j in range(-64,65):
    t=j/8
    r=sqrt(1+t*t)
    a=r-t
    b=1+a*a
    y,z=2*a/b,(1-a*a)/b
    close=lambda x,y: isclose(x,y,rel_tol=1e-11,abs_tol=1e-12)
    check(close(y,1/r) and close(z,t/r))
    check(close(z+(t*y-z)/(r*r),t/r))
    W=[[-2,-2j*(t+r)],[2j*(t-r),2]]
    check(abs(W[0][0]*W[1][1]-W[1][0]*W[0][1])<1e-11)
    check(close(sum(abs(c)**2 for row in W for c in row),16*r*r))
    for c,d in zip(*W):
        check(abs(d-1j*a*c)<1e-11)
    for eps in (0.125,0.5,0.875):
        x=t/r
        g=eps/r
        for sign in (-1,1):
            lam=sign*sqrt(t*t+eps**2)/r
            check(close((lam-x)*(lam+x),g*g))
            check(eps<=abs(lam)+1e-13 and abs(lam)<1)
print("129 momenta, 3 couplings, rank and both hybrid eigenvalues verified")
