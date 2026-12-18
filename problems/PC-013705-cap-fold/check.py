from math import sqrt
p0=-1j
for x in [-.9,-.1,0,.1,1,9]:
    for s in [1,-1]:
        u=s*complex(x)**.5
        N=u+p0
        qi=1+x+2*N*p0-N*N
        if abs(qi)>1e-12 or abs((p0-N)**2-x)>1e-12: raise ArithmeticError
    print("x",x,"cap closed")
for h in [1e-3,1e-6,1e-9]:
    x=sqrt(h)
    print("h",h,"leading gradient ratio %.9f"%(h/(4*x**1.5)))
