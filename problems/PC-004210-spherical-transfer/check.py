from math import sin,cos,pi,sqrt
for a in [.2,.5,.68]:
    vals=[]
    for m in (64,128):
        A=B=C=0.
        for i in range(m):
            x=2*pi*i/m
            for j in range(m):
                y=2*pi*j/m
                c=sqrt(1-a*a*(cos(x)**2+cos(2*y)**2))
                A+=2*c*cos(2*x)
                B+=c*sin(2*x)**2*cos(4*y)
                C+=c*sin(2*x)*sin(2*x+4*y)
        if A>=0 or B>=0 or abs(B-C)>1e-8: raise ArithmeticError
        vals.append(4*A*B/m**4)
    if abs(vals[0]-vals[1])>1e-6: raise ArithmeticError
    print(a,"outward flux",*(format(v,'.9f') for v in vals))

# Manufactured stationary Galerkin fields. Fourier signs +/- denote
# Elsasser variables. Unprojected nonlinear output is safe in products
# with solenoidal fields. Test a strictly perpendicular and a tilted set.
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def mul(s,v):
    return tuple(s*x for x in v)
def norm(x):
    return sqrt(sum(abs(z)**2 for z in x))
zero=(0j,0j,0j)
for tilt in (0,1,2):
    t={1:{},-1:{}}
    p={1:{},-1:{}}
    z={1:{},-1:{}}
    for s in (1,-1):
        for j,(x,y,h) in enumerate(((1,0,0),(0,2,tilt),(1,2,tilt),(2,2,tilt))):
            for e in (1,-1):
                k=(e*x,e*y,e*h)
                t[s][k]=mul((s+j+1+1j*e*(s-j))*.1,(-y,x,0))
                p[s][k]=mul((s-j+2+1j*e*(s+j+1))*.06,(-h*x,-h*y,x*x+y*y))
                z[s][k]=add(t[s][k],p[s][k])
                if abs(dot(k,z[s][k]))>1e-10:raise ArithmeticError
    def adv(a,b,k):
        y=zero
        for q,u in a.items():
            r=add(k,mul(-1,q))
            if r in b:y=add(y,mul(1j*dot(u,r),b[r]))
        return y
    def ip(a,b):
        return sum((v*w.conjugate()).real for v,w in zip(a,b))
    for cutoff2 in (1,4+tilt**2,5+tilt**2):
        def low(x):
            return {k:v for k,v in x.items() if dot(k,k)<=cutoff2}
        def F(a,b,c):
            return sum(ip(adv(a,b,k),w) for k,w in low(c).items())
        def major(x,comp=slice(None),der=None):
            return sum(norm(u[comp])*(norm(k[der]) if der else 1) for k,u in x.items())
        total=toroidal=net=rem=bound=0
        for s in (1,-1):
            total+=F(z[-s],z[s],z[s])/2
            toroidal+=F(t[-s],t[s],t[s])/2
            rem+=(F(p[-s],t[s],t[s])+F(z[-s],p[s],t[s]))/2
            for k,v in low(p[s]).items():
                N=adv(z[-s],z[s],k)
                forcing=add(add(N,mul(-dot(k,N)/dot(k,k),k)),
                            mul(.125*dot(k,k)-1j*s*k[2],z[s][k]))
                net+=(ip(forcing,v)-.125*dot(k,k)*ip(v,v))/2
            bound+=(major(low(t[s]))*(major(p[-s],slice(2))*major(t[s],der=slice(2))+
                     major(p[-s],slice(2,3))*major(t[s],der=slice(2,3)))+
                     major(p[s],slice(2))*major(z[-s])*major(low(t[s]),der=slice(None)))/2
        if abs(total-toroidal-net-rem)>1e-10 or abs(rem)>bound+1e-10:raise ArithmeticError
        if not tilt and (bound!=0 or abs(rem)>1e-10):raise ArithmeticError
        print("tilt, cutoff squared, total, toroidal, p input less dissipation, remainder",
              tilt,cutoff2,*(round(x,7) for x in (total,toroidal,net,rem)))
