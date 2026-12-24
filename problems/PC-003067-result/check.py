def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,sinh,cosh,sqrt,pi,log,atan
def stage(q,h,g):
    if g>0:c,s=cos(sqrt(g)*h),sin(sqrt(g)*h)/sqrt(g)
    elif g==0:c,s=1.,h
    else:c,s=cosh(sqrt(-g)*h),sinh(sqrt(-g)*h)/sqrt(-g)
    a,b=q
    return c*a+s*b,c*b-g*s*a
def divergence(x):
    p=2*atan(x)/pi
    q=2*atan(x*2)/pi
    return q*log(q/p)+(1-q)*log((1-q)/(1-p))
for g in (0,.5,.9,1.,1.2):
    pair=[(1,1j),(1,1j)]
    D=[]
    for v in (0,g,g,-g,g,-g,g,-g,g,-g):
        pair=[stage(w,pi/2,1+s*v) for w,s in zip(pair,[1,-1])]
        check(all(abs((a.conjugate()*b).imag-1)<1e-8 for a,b in pair))
        ratio=abs(pair[0][0])/abs(pair[1][0])
        D.append(divergence(ratio))
    check(min(D)>0 and max(D)<(4-1-log(4))/2)
    print(g,*[round(D[i],8) for i in [0,1,3,5,7,9]],"final ratio",round(ratio,7))
