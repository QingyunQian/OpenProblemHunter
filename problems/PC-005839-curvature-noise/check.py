from math import sqrt,exp,pi
# Direct oscillator Fock-space test Q = :(a+a*)^2:.
for z in (.6+.3j,1.5+.2j):
    for b in (1j,1,-.4+.1j):
        v=[exp(-abs(z)**2/2)]
        for n in range(1,80): v.append(v[-1]*z/sqrt(n))
        v=[x*(1+(-1)**n*b) for n,x in enumerate(v)]
        def dot(x,y): return sum(s.conjugate()*t for s,t in zip(x,y)).real
        q=[2*n*x+(sqrt(n*(n-1))*v[n-2] if n>=2 else 0)+(sqrt((n+2)*(n+1))*v[n+2] if n+2<len(v) else 0) for n,x in enumerate(v)]
        var=dot(q,q)/dot(v,v)-(dot(q,v)/dot(v,v))**2
        r=2*b.real*exp(-2*abs(z)**2)/(1+abs(b)**2)
        c,d=4*z.real**2,-4*z.imag**2
        pred=2+4*(c+r*d)/(1+r)+r*(c-d)**2/(1+r)**2
        if abs(var-pred)>1e-10: raise ArithmeticError((var,pred))
        print(z,b,"variance",round(var,8),"ordered part",round(r*(c-d)**2/(1+r)**2,8))
print("vacuum bound coefficient",1/(18*pi**4))
