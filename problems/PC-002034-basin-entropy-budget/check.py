from math import exp,log
for b in (-1.,1.):
    v=-b/(1+exp(2-b))
    def values(t):
        p=1/(1+exp(2/t-b))
        a=-p*log(p)-(1-p)*log(1-p)
        x=a+v+b*p
        d=p*(1-p)*(2/t)**2
        m=p*(1-p)*2*b/t
        return a/x,((1-a/x)*d-m)/x,1/(a*t),1/(x*t)
    y=[];u=[]
    for j in range(41):
        t=.85+.01*j
        r,g,i,k=values(t)
        if abs(g-(values(t*exp(1e-6))[0]-values(t*exp(-1e-6))[0])/2e-6)>1e-7:raise ArithmeticError
        y.append(i);u.append(k)
    d=max(abs(i*l-j*k)/(k+l) for i,k in zip(y,u) for j,l in zip(y,u))
    z=max((i-d)/k for i,k in zip(y,u))
    if abs(max(abs(i-z*k) for i,k in zip(y,u))-d)>1e-10:raise ArithmeticError
    print(b,"anchor ratio, slope",values(1)[:2],"minimax error C/log(10)=1",d)

from math import exp,log
def budgets(T,groups):
    energies=(0.,0.,1.,1.)
    a=[exp(-e/T) for e in energies]
    rows=[]
    for group in groups:
        z=sum(a[j] for j in group)
        h=sum(a[j]*energies[j] for j in group)/z
        entropy=log(z)+h/T
        c=sum(a[j]*(energies[j]-h)**2 for j in group)/(z*T*T)
        rows.append((z/sum(a),h,entropy,c))
    A=-sum(w*log(w) for w,h,s,c in rows)
    X=A+sum(w*s for w,h,s,c in rows)
    mean=sum(w*h for w,h,s,c in rows)
    D=sum(w*(h-mean)**2 for w,h,s,c in rows)/(T*T)
    M=sum(w*(h-mean)*s for w,h,s,c in rows)/T
    B=sum(w*c for w,h,s,c in rows)
    return X,D+B,A/X,M,B
prev=None
for t in (.35,.5,.75,1.,1.5,2.):
    l,r,z=[budgets(t,g) for g in (((0,1),(2,3)),((0,2),(1,3)),((0,1,2),(3,)))]
    if any(abs(l[j]-x[j])>1e-12 for j in (0,1) for x in (r,z)):raise ArithmeticError
    if not z[3]<0 or abs(l[4])+abs(l[3])+abs(r[3])+abs(r[4]-r[1])>1e-12:raise ArithmeticError
    if prev and not (l[2]>prev[0] and r[2]<prev[1]):raise ArithmeticError
    prev=(l[2],r[2])
print("18 partitions and temperatures, equal calorimetry, opposite ratio trends")
