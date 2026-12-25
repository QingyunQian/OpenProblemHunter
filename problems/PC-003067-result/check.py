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

# Second experiment, k=1/2. De Sitter from eta=-15 to 0, then matter scale factor.
def minimal(state,x,y,k2):
    a,b=state
    if k2==0:
        A=(a+x*b)/(3*x*x)
        B=x*(a-A*x*x)
        return A*y*y+B/y,2*A*y-B/(y*y)
    # Inverse Darboux map at x, constant-frequency flow, forward map at y.
    f=(-a/x-b)/k2
    df=a+f/x
    g,dg=stage((f,df),y-x,k2)
    z=dg-g/y
    return z,-k2*g-z/y
def trial(g,curved):
    pair=[(1,1j),(1,1j)]
    results=[]
    for x,y,r in [(-16,-2,1),(-2,-1,1)]+[(2+j*pi/2,2+(j+1)*pi/2,(-1)**j) for j in range(8)]:
        new=[]
        for w,s in zip(pair,[1,-1]):
            k2=.25+s*g*r
            val=minimal(w,x,y,k2) if curved else stage(w,y-x,k2)
            if curved:
                rev=minimal(val,y,x,k2)
                check(max(abs(z-w0) for z,w0 in zip(rev,w))<1e-6)
            check(abs((val[0].conjugate()*val[1]).imag-1)<1e-6)
            new.append(val)
        pair=new
        ratio=abs(pair[0][0]/pair[1][0])
        results.append(divergence(ratio))
    check(0<min(results)<=max(results)<(4-1-log(4))/2)
    return results
for g in (0,.05,.15,.25,.30):
    m=trial(g,True)
    f=trial(g,False)
    print("k=0.5",g,"cross, inflation end, periods 1 to 4",*[round(m[j],8) for j in (0,1,3,5,7,9)],"flat final",round(f[-1],8))
    if g:check(abs(m[-1]-f[-1])>1e-5)
