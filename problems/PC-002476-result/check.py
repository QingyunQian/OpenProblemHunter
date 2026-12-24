def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import exp,pi
for sign in [-1,1]:
    mu=sign/2
    for z in [-1,1]:
        def amp(t):
            S=z+t
            return exp(-1j*(pi/8*S*S+pi/2*mu*S))
        check(abs(z*amp(-1)/amp(1)+sign)<1e-12)
        for p in [-3,.25,2]:
            S=z+1
            echo=sum(pi/16*(p+d*S)**2+pi/4*(d*mu)*(p+d*S) for d in [1,-1])
            check(abs(exp(-1j*echo)-exp(-1j*pi/8*p*p)*amp(1))<1e-12)
print("all four readout branches and twelve translated phase checks")
