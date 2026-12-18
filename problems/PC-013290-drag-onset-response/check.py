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
