# SPDX-License-Identifier: Apache-2.0
"""Independent check of both compact tests by ball Taylor models.
Uses python-flint 0.9.0. No imports from the integer certificate.
"""
if not __debug__:
    raise RuntimeError("Use an interpreter with assertions enabled")
from math import factorial
from flint import arb, acb, acb_poly as poly, ctx

ctx.prec=360
END=arb(1)/4
ERR=arb("1e-44")
def norm1(p):
    return sum(map(abs,p.coeffs()),arb(0))

def make(b):
    # Different route to the coefficients: integrate each layer separately.
    A,B=[],[]
    for k in range(1,128):
        d=2*(arb(k+1).digamma()+arb(k+2).digamma())
        f=arb(1)/(64*factorial(k)*factorial(k+1))
        a=arb(0)
        c=arb(0)
        for n,v in enumerate(b):
            l=arb(k)/2+1+n
            g=f*v*l.gamma()/factorial(n)
            a+=g*(l.digamma()-d)
            c+=4*g
        A.append(a)
        B.append(c)
    return poly(A),poly(B)

def image(m,z):
    A,B=m
    q=(z/2)**2
    e=arb(0,ERR)
    return A(q)+B(q)*(z/2).log()+acb(e,e)

def model(m,c,d,real_test):
    # z=c+d*w, -1<=w<=1. Return centre and an upper bound on its variation.
    f,g=m
    z=poly([c,d])
    q=(z*z)*acb(END)
    a,b=f(q),g(q)
    r=abs(d/c)
    assert r<arb(1)/3 and abs(c)+abs(d)<25
    u=d/c
    L=poly([(c/2).log()]+[(-1)**(k+1)*u**k/k for k in range(1,49)])
    err=ERR+norm1(b)*r**49/(49*(1-r))
    p=a+b*L
    if real_test:
        w=-(z+1)**2
        p*=w
        err*=norm1(w)
    return p[0],sum(map(abs,p.coeffs()[1:]),arb(0))+err

def piece(a,b,ms,dep=0):
    assert dep<20
    c,d=(a+b)/2,(b-a)/2
    if abs(d/c)<arb(1)/3:
        if len(ms)==1:
            z,e=model(ms[0],c,d,True)
            if z.real-e>arb(1)/8:
                return 1,arb(0)
        else:
            pairs=[model(m,c,d,False) for m in ms]
            if all(abs(z)>e for z,e in pairs):
                v=sum(z/abs(z) for z,e in pairs).conjugate()
                if all((v*z).real>abs(v)*e for z,e in pairs):
                    return 1,(image(ms[0],b)/image(ms[0],a)).arg()
    u,x=piece(a,c,ms,dep+1)
    v,y=piece(c,b,ms,dep+1)
    return u+v,x+y

def box(ms,x1,y1,x2,y2):
    p=[acb(x,y)/4 for x,y in [(x1,y1),(x2,y1),(x2,y2),(x1,y2)]]
    tot=0
    count=0
    for a,b in zip(p,p[1:]+p[:1]):
        n,w=piece(a,b,ms)
        count+=n
        tot+=w
    wid=tot/(2*arb.pi())
    assert wid>arb(1)/2 and wid<arb(3)/2
    print(count,"Taylor segments. Winding = 1.")

if __name__=="__main__":
    good=make([arb(j)/7 for j in [384,-4896,16704,-27552,23040,-7680]])
    n,_=piece(acb(0,END),acb(0,24),[good])
    print(n,"Taylor segments. Real part > 1/8.")
    c0=make([-48,912,-3168,3840,-1536])
    c1=make([-16,384,-1456,1856,-768])
    c2=make([144,-2256,7104,-8064,3072])
    box([c0,c1],1,42,24,56)
    box([c1,c2],1,20,16,44)
