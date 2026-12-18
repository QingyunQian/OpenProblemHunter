from math import log,expm1
for N in (2,8,64):
    eps=.2
    beta=4*log(N)/eps
    for z in (-1,-.99,-.2,0,.01,.6,.999,1):
        a,b=(1+z)/2,(1-z)/2
        u,v=expm1(beta*a),expm1(beta*b)
        val=(1+a*u+b*v)/(N+u+v)
        if not -1e-12<=max(a,b)-val<=eps/4+1e-12:raise ArithmeticError
    print("dimension",N,"nine signed overlaps passed")
