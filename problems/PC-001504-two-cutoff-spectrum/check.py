from math import sqrt
def first(w,N,parity):
    ns=list(range(parity,N+1,2))
    lo,hi=0.,10.
    for _ in range(58):
        z=(lo+hi)/2
        prev=1.
        for n in ns:
            pivot=w*(n+.5)+(2*n+1)/(4*w)-z-(n*(n-1)/(16*w*w*prev) if n>1 else 0)
            if pivot<=0:break
            prev=pivot
        else:
            lo=z
            continue
        hi=z
    return (lo+hi)/2
for d in (3,4):
    w=(d-2)/2
    err=[]
    for N in (6,12,24,48):
        gap=first(w,N,1)-first(w,N,0)
        err.append(abs(gap-sqrt(w*w+1)))
    if err[-1]>1e-8 or err[1]>err[0] or err[2]>err[1]:raise ArithmeticError
    print(d,err,"delta at K=16 E=4",1/((17+w)**2+1-4))

# K=1. Orthonormal harmonics: constant, axial, then d-1 transverse.
from fractions import Fraction as F
from math import atan2, sin, cos, floor
def basis(ws,limit):
    if not ws:
        return [()]
    return [(n,)+s for n in range(1+floor(limit/ws[0]+1e-12))
            for s in basis(ws[1:],limit-n*ws[0])]

def bare(ws,s):
    return sum(w*(n+.5) for w,n in zip(ws,s))

def q(s,i,ws):
    for step in (-1,1):
        n=s[i]+step
        if n>=0:
            yield s[:i]+(n,)+s[i+1:],sqrt(max(n,s[i])/(2*ws[i]))

def act(s,ws,V):
    out={s:bare(ws,s)}
    for i,row in enumerate(V):
        for j,v in enumerate(row):
            if v:
                for t,b in q(s,j,ws):
                    for u,a in q(t,i,ws):
                        out[u]=out.get(u,0.)+.5*v*a*b
    return out

def diagonal(A):
    # Cyclic Jacobi for small real symmetric matrices.
    n=len(A)
    vec=[[float(i==j) for j in range(n)] for i in range(n)]
    for _ in range(60):
        if all(abs(A[i][j])<2e-14 for i in range(n) for j in range(i)):break
        for i in range(n):
            for j in range(i):
                h=A[i][j]
                if abs(h)<1e-15:continue
                angle=.5*atan2(2*h,A[i][i]-A[j][j])
                c,s=cos(angle),sin(angle)
                x,y=A[i][i],A[j][j]
                A[i][i],A[j][j]=c*c*x+s*s*y+2*s*c*h,s*s*x+c*c*y-2*s*c*h
                A[i][j]=A[j][i]=0.
                for k in range(n):
                    vi,vj=vec[k][i],vec[k][j]
                    vec[k][i],vec[k][j]=c*vi+s*vj,c*vj-s*vi
                    if k!=i and k!=j:
                        a,b=A[k][i],A[k][j]
                        A[k][i]=A[i][k]=c*a+s*b
                        A[k][j]=A[j][k]=c*b-s*a
    else:raise ArithmeticError("Jacobi")
    return sorted((A[i][i],[row[i] for row in vec]) for i in range(n))

def ref(d):
    # Rigorous rational squared-frequency bracket. On the axial chain
    # eliminate degrees l>=2 by an upper/lower continued fraction.
    w=F(d-2,2)
    def pivot(z,upper):
        L=14
        # Last Schur subtraction <= (1/50)^2/(omega_{L+1}^2 + v - z)
        sub=F(0) if upper else F(1,2500)/((w+L+1)**2+F(2,25)-z)
        for l in range(L,-1,-1):
            value=(w+l)**2+F(1,10)-z-sub
            if l:
                if value<=0: raise ArithmeticError
                sub=F(l*(l+d-3),2500*(2*l+d-4)*(2*l+d-2))/value
        return value
    lo,hi=w*w+F(2,25),w*w+F(3,25)
    if pivot(lo,False)<=0 or pivot(hi,True)>=0:raise ArithmeticError
    for _ in range(52):
        z=(lo+hi)/2
        if pivot(z,False)>0:lo=z
        elif pivot(z,True)<0:hi=z
        else:break
    if hi-lo>F(1,10**15):raise ArithmeticError
    print("exact squared gap bracket",lo,hi)
    return sqrt(float(lo)),sqrt(float(hi))

for d in (3,4):
    w=(d-2)/2
    ws=[w]+[w+1]*d
    V=[[.1*(i==j) for j in range(d+1)] for i in range(d+1)]
    V[0][1]=V[1][0]=t=.02/sqrt(d)
    C=[[v+(ws[i]**2 if i==j else 0) for j,v in enumerate(row)] for i,row in enumerate(V)]
    angle=.5*atan2(2*t,C[1][1]-C[0][0])
    c,s=cos(angle),sin(angle)
    R=[[float(i==j) for j in range(d+1)] for i in range(d+1)]
    R[0][0]=R[1][1]=c
    R[1][0],R[0][1]=-s,s
    def rotate(A):
        return [[sum(R[i][a]*A[i][j]*R[j][b] for i in range(d+1) for j in range(d+1)) for b in range(d+1)] for a in range(d+1)]
    Ct=rotate(C)
    if any(abs(x)>1e-13 for i,row in enumerate(Ct) for j,x in enumerate(row) if i!=j):raise ArithmeticError
    om=[sqrt(row[i]) for i,row in enumerate(Ct)]
    neg=[[-x for x in row] for row in rotate(V)]
    W=.65 if d==3 else 1.1
    E=1.5
    v,B=.08,.12
    delta=B**2/((w+2)**2+v-E)
    ek=floor(W/sqrt(v))*delta/(2*sqrt(v))
    if E<=W**2+delta:raise ArithmeticError
    U=sum(om)/2+W+ek
    M=sum(z*z for state in basis(om,W+ek) for z in act(state,om,neg).values())
    lo,hi=ref(d)
    if not 0<lo<=hi<W<min(2*lo,sqrt((w+1)**2+v)) or not hi<=om[0]<=lo+ek:raise ArithmeticError
    print("d",d,"reference %.12f K=1 %.12f eK %.8g M %.9g"%(lo,om[0],ek,M))
    last=float("inf")
    for extra in (2,3,4,5):
        N=sum(ws)/2+extra
        if N<=U:raise ArithmeticError
        eta=(sqrt(U)+sqrt((1+B/w**2)*M/N))**2/(1-U/N)-U
        states=basis(ws,extra)
        actions=[act(state,ws,V) for state in states]
        A=[[r.get(u,0.) for u in states] for r in actions]
        if max(abs(A[i][j]-A[j][i]) for i in range(len(A)) for j in range(len(A)))>1e-12:raise ArithmeticError
        pairs=diagonal(A)
        vals=[p[0] for p in pairs]
        bound=[]
        for parity,(mu,vec) in enumerate(pairs[:2]):
            beta=sum(ws)/2+([2*w,min(3*w,w+1)][parity])
            y={}
            for state,r,z in zip(states,actions,vec):
                if sum(state)%2!=parity and abs(z)>1e-9:raise ArithmeticError
                for u,x in r.items():
                    y[u]=y.get(u,0.)+z*x
                y[state]=y.get(state,0.)-mu*z
            if beta<=mu:raise ArithmeticError
            bound.append(sum(x*x for x in y.values())/(beta-mu))
        rr=om[0]**2
        r2=(.02*s)**2*2*(d-1)/(d*(d+2))
        harm=r2/(((w+1)**2+v-rr)*2*sqrt(w*w+v))
        small=vals[1]-vals[0]-bound[1]-harm,vals[1]-vals[0]+bound[0]
        if not 0<small[0]<=lo<=hi<=small[1]: raise ArithmeticError
        print("residual enclosure [%.12f,%.12f]"%small)
        gap=vals[1]-vals[0]
        if not gap-eta-ek<=lo<=hi<=gap+eta or eta>=last:raise ArithmeticError
        if any(not -1e-10<=vals[j]-sum(om)/2-j*om[0]<=eta for j in (0,1)):raise ArithmeticError
        last=eta
        print("N %.2f size %d gap %.10f eta %.9g interval [%.9g,%.9g]"%(N,len(states),gap,eta,gap-eta-ek,gap+eta))
