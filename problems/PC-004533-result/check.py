def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,pi
def zeros(n):
    for j in range(n):
        l,r=(j+.3)*pi,(j+1)*pi
        def fn(t):return (t*t-2)*sin(t)+2*t*cos(t)
        for _ in range(56):
            s=(l+r)/2
            if fn(l)*fn(s)>0:l=s
            else:r=s
        check(abs(fn((l+r)/2))<1e-7)
        yield (l+r)/2
B=15.68
roots=list(zeros(96))
def alpha(w,a,loss=1,count=48):
    t=(a/100)**3
    d=0
    for u in roots[:count]:
        x=sum(p*p/((v*u/a)**2-w*w-1j*loss*g*w) for p,g,v in [(60.9,1.99,1130),(10.7,6.67,199)])
        d+=2*x/(3*(u*u-2)*(1+x/B))
    return (B-1)/(B+2)+t*(3/(B+2))**2*d/(1-d*(2-2*t*(B-1)/(B+2))/B)
for a in (100,90,80,70):
    for k in (48,96):
        def y(j):return j*.01*alpha(j*.01,a,1,k).imag
        t=[y(j) for j in range(1702)]
        j=next(j for j in range(1,1100) if t[j-1]<t[j]>t[j+1])
        b=next(i for i in range(j,1700) if t[i-1]>t[i]<t[i+1])
        area=.01*(sum(t[:b])+t[b]/2)
        check(t[j]>t[b]>0 and area>0)
        print(a,k,j,b,'%.6f %.6f %.6f'%(t[j],area,1-t[b]/t[j]))
