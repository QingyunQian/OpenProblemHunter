from math import exp,sqrt,pi,sin,cos
def C(x): return exp(-x*x/4)
h=1e-4
for d in [0,1,sqrt(2),2,4]:
    g=(.5-d*d/4)*C(d)
    a=(2*C(d)-C(d+h)-C(d-h))/h**2
    m=40000
    dx=20/m
    b=sum(exp(-((i*dx-10)**2+(i*dx-10-d)**2)/2)*dx/sqrt(pi) for i in range(m))
    if abs(g-a)>1e-7 or abs(b-C(d))>1e-10: raise ArithmeticError
    print("d %.6f overlap %.8f cross %.8f"%(d,b,g))
for w in [.2,pi,2*pi,3*pi]:
    x=sum(2*(1-i/20000)*cos(w*i/20000)/20000 for i in range(20000))-1/20000
    if abs(x-(2*sin(w/2)/w)**2)>1e-7: raise ArithmeticError
    print("wh %.6f shape %.8f"%(w,x))

def shape(w,law):
    return sum(p*t*(sin(w*t/2)/(w*t/2) if w else 1)**2 for t,p in law)/sum(t*p for t,p in law)
for law in [[(1,1)],[(1,.5),(2,.5)],[(1,.5),(sqrt(2),.5)]]:
    f=shape(2*pi,law)
    step=.0005
    curv=12*(1-shape(step,law))/step**2
    mom=sum(t**3*p for t,p in law)/sum(t*p for t,p in law)
    if abs(curv-mom)>2e-6 or (f<1e-16)!=all(t==int(t) for t,p in law): raise ArithmeticError
    print("F(2pi) %.8f, -6F'' %.8f, exact moment %.8f"%(f,curv,mom))
