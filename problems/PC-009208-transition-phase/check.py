import cmath
a,b,c,d=.7+.35j,1.1-.2j,.08j,.3-.35j
p=a+d
p2=a*a+d*d+2*b*c
e=(p*p-p2)/2
if abs(e-(a*d-b*c))>1e-13: raise ArithmeticError
r=cmath.sqrt(p*p-4*e)
roots=[(p+r)/2,(p-r)/2]
v=sum(z*cmath.log(z) for z in roots).imag
def phase(s):
    return cmath.phase(sum(z*cmath.exp(s*cmath.log(z)) for z in roots))
for h in [1e-3,1e-4,1e-5]:
    q=(phase(h)-phase(-h))/(2*h)
    if abs(q-v)>h*h+1e-10: raise ArithmeticError
    print("step %g phase %.9f target %.9f"%(h,q,v))
for s in (-.003,.003):
    x,y=roots
    u,w=[cmath.exp(s*cmath.log(z)) for z in roots]
    c2=(u-w)/(x-y)
    c1=u-c2*x
    w1=.22+.01j
    fringe=(c1/w1*(p*w1)+c2/w1**2*(p2*w1**2))/(abs(c1/w1)+abs(c2/w1**2))
    if abs(cmath.phase(fringe)-phase(s))>1e-13: raise ArithmeticError("label")
    print("calibrated",s,round(cmath.phase(fringe),10))
