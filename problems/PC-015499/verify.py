"""Published simulation scales + bounded pair momenta, energies in meV."""
from math import cos, exp, pi, sqrt, tanh, hypot

def scales(T):
    D = 16*tanh(1.753*sqrt((87/T-1)/.562))
    depth = 6.9-.00707*T
    width0 = (18+.000556*T*T)/1.665
    target = width0+10*(1+tanh((T-60)/12))/1.665
    return D,depth,width0,target

def require(x):
    if not x:
        raise ArithmeticError

def bound(t,D,s,g,scale=1.0):
    require(0<=t*D*scale<=pi)
    return .5*(cos(t*D*scale)*exp(-.5*(s*t)**2)
               -cos(t*D)*exp(-.5*(g*t)**2))

def demo(T,m):
    D,d,s,g=scales(T)
    alpha=.5
    partner=lambda q:d*(q*q-2*q)
    B=lambda h:.5*(h+hypot(h,2*D))
    span=B(partner(-alpha))-B(partner(alpha))
    shift=span**2/4
    excess=g*g-s*s
    freq=.060
    tv=bound(freq,D,s,g)
    tv10=bound(freq,D,s,g,1.10)
    # Equal probability per bin at midpoints of [-alpha,alpha].
    # Coherent weight is phenomenological.
    w=max(0.,1-T/66)
    lines=[]
    for i in range(m+1):
        q = 0 if i==m else alpha*((2*i+1)/m-1)
        a = w if i==m else (1-w)/m
        b = B(partner(q))
        c = D**2/b
        z = c/(b+c)
        lines.extend([(-b,a*z),(c,a*(1-z))])
    for k,target in enumerate((1,0,D*D)):
        require(abs(sum(x**k*p for x,p in lines)-target)<1e-8)
    neg=lines[::2]
    area=sum(p for x,p in neg)
    center=sum(x*p for x,p in neg)/area
    var=sum((x-center)**2*p for x,p in neg)/area
    require(var<=shift+1e-8)
    # Mode of the isolated convolved occupied branch.
    left=min(x for x,p in neg)
    right=max(x for x,p in neg)
    require(right-left<2*s)
    def weight(x):
        return [p*exp(-.5*((x-y)/s)**2) for y,p in neg]
    for _ in range(55):
        x=(left+right)/2
        if sum((y-x)*v for (y,p),v in zip(neg,weight(x)))>0:
            left=x
        else:
            right=x
    peak=sum(weight(x))/(sqrt(2*pi)*s)
    require(exp(-var/(2*s*s))-1e-10<=peak*sqrt(2*pi)*s/area<=1+1e-10)
    return D,d,s,g,excess,shift,tv,tv10,area,sqrt(s*s+var),peak

print("T D d s g excess cap TV TV10 area width_minus peak_minus")
for T in (35,50,60,66,72,80,85):
    row=demo(T,4096)
    coarse=demo(T,1024)
    require(max(abs(a-b) for a,b in zip(row,coarse)) < 1e-5)
    print(T,*("%.6f"%v for v in row))
