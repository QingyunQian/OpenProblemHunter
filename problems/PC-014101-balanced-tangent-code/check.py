from math import pi,cos,sin,log,sqrt
def entropy(u,D):
    p=sin(u)**2
    return -p*log(p/D)-(1-p)*log(1-p)
u=.32
c=sin(2*u)*log((cos(u)/sin(u))**2)
for D in (8,2**40,2**100):
    b=log(D)
    A=b/sqrt(b*b+c*c)
    B=c/sqrt(b*b+c*c)
    def total(t):return entropy(u+A*t,1)+entropy(pi/4-B*t,D)
    if abs((total(1e-5)-total(-1e-5))/2e-5)>1e-7:raise ArithmeticError
    print(D,A*c,B*b)
for angle in (0,.22,.71):
    x=sum(abs(cos(j*pi/4096-angle)) for j in range(4096))/4096
    if abs(x-2/pi)>1e-6:raise ArithmeticError
print("angular quadrature passed")

# Direct encoded Schmidt probabilities grouped by geometric multiplicity.
for D in (8,32,4096):
    b=log(D);A=b/sqrt(b*b+c*c);B=c/sqrt(b*b+c*c)
    phase=complex(A,B)
    for z in (phase,1j*phase,1,1j,.25-.79j):
        def measure(t):
            w=t*z*phase.conjugate()
            probs=[]
            for m,dm in ((cos(u),-sin(u)),(sin(u),cos(u))):
                probs.append([abs(m+w*(A*dm-B*sign*m))**2/(2*(1+abs(w)**2))
                              for sign in (-1,1)])
            mp=[sum(row) for row in probs]
            gp=[sum(col) for col in zip(*probs)]
            return -sum(p*log(p) for p in mp),-sum(p*log(p) for p in gp)+gp[1]*b
        plus,minus=measure(1e-5),measure(-1e-5)
        dm,dg=[(i-j)/2e-5 for i,j in zip(plus,minus)]
        decoded=A*(phase.conjugate()*z).real
        if max(abs(dm-c*decoded),abs(dg+c*decoded))>1.e-7:raise ArithmeticError
        if z==1 and abs(decoded-A*A)>1.e-12:raise ArithmeticError
        if z==1j*phase and (abs(decoded)>1e-12 or abs(z.real+B)>1e-12):raise ArithmeticError
print("15 complex directions, both marginal derivatives and two mismatches passed")
