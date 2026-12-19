from math import exp,cos,sin
for w in [.05,.2,.4]:
    # unit extension rate, thermal age t in relaxation units
    m=100000
    h=120/m
    a=r=0
    for i in range(m):
        t=(i+.5)*h
        a+=exp(-t)*exp(2*w*t)*h
        r+=exp(-t)*(cos(w*t)**2+sin(w*t)**2)*h
    if abs(a-1/(1-2*w))>1e-6 or abs(r-1)>1e-6: raise ArithmeticError
    print("lambda %.3f stretch %.7f rotation %.7f"%(w,a,r))
for e in [.01,.02,.04]:
    # R=2(W-1)+(W-1)^2
    W=(1+.001/e)**.5
    if abs(e*(W*W-1)-.001)>1e-14: raise ArithmeticError
    print("fraction",e,"detection W %.7f"%W)

from math import log
gamma=log((1+exp(2))/2)
if not 1/gamma<.8<1: raise ArithmeticError
for lam in (.5,.8,1.):
    ratio=exp(gamma-1/lam)
    # Enumerate 10 blocks independently of the moment formula.
    direct=sum(exp(2*bin(i).count("1")-10/lam) for i in range(1024))/1024
    if abs(direct-ratio**10)>1e-10*(1+direct):raise ArithmeticError
    print("lambda %.3f mean threshold %.7f ratio %.7f"%(lam,1/gamma,ratio))
