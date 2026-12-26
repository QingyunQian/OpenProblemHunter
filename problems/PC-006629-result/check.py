def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,exp,hypot,copysign
from cmath import exp as cexp
def spectrum(j,beta=.01,initial=0):
    n=j+1
    A=[[0.]*n for _ in range(n)]
    V=[[float(k==i) for k in range(n)] for i in range(n)]
    for i in range(n):
        z=j-2*i
        A[i][i]=j*(j+1)+.6*z*z
        if i:
            A[i-1][i]=A[i][i-1] =beta*sqrt((j-z)*(j+z+1)*(j-z-1)*(j+z+2))
    for _ in range(50):
        changed=False
        for p in range(n):
            for q in range(p):
                if abs(A[p][q])<1e-13:continue
                changed=True
                w=(A[q][q]-A[p][p])/(2*A[p][q])
                t=copysign(1,w)/(abs(w)+hypot(1,w))
                c=1/hypot(1,t);s=c*t
                A[p][p]-=t*A[p][q];A[q][q]+=t*A[p][q]
                A[p][q]=A[q][p]=0.
                for i in range(n):
                    V[i][p],V[i][q]=c*V[i][p]-s*V[i][q],s*V[i][p]+c*V[i][q]
                    if i in (p,q):continue
                    a,b=A[i][p],A[i][q]
                    A[p][i]=A[i][p]=c*a-s*b
                    A[q][i]=A[i][q]=s*a+c*b
        if not changed:break
    check(not changed)
    E=[A[i][i] for i in range(n)]
    def state(t):
        v=[V[initial][i]*cexp(-1j*E[i]*t) for i in range(n)]
        return [sum(a*b for a,b in zip(row,v)) for row in V]
    check(max(abs(z-(k==initial)) for k,z in enumerate(state(0)))<1e-10)
    return max(E),state
for j in (6,12,24,48):
    x,v=spectrum(j);y,w=spectrum(j+1)
    gap=1.6*(2*j+1)+1
    err=0
    for l in range(101):
        t=l*.05
        a,b=v(t),w(t)
        exact=sum(z*b[i].conjugate()*sqrt((2*j-2*i+1)*(2*j-2*i+2)/((2*j+1)*(2*j+2))) for i,z in enumerate(a))
        err=max(err,abs(exact-cexp(1j*gap*t))*exp(-.04*t))
    print(j,'spacing %.7f shift %.7f max error %.7f'%(y-x,y-x-gap,err))
    check(err<.0015 and abs(y-x-gap)<.001)

def sector(j,coef,index):
    x,v=spectrum(j,coef,index)
    y,w=spectrum(j+1,coef,index)
    for l in range(101):
        t=.05*l
        u,z=v(t),w(t)
        yield sum(a*z[i].conjugate()*sqrt((2*j-2*i+1)*(2*j-2*i+2)/((2*j+1)*(2*j+2))) for i,a in enumerate(u))
for j in (6,12,24,48):
    bound=2*5*.02*sqrt((j*(2*j-1)+(j+1)*(2*j+1))/2)
    print('j',j,'Duhamel at five %.5f'%bound)
    if j>=12:check(bound>2)
j=48
for coef,weight in [(.01,0),(.05,0),(.1,0),(.01,.01)]:
    main=list(sector(j,coef,0))
    extra=list(sector(j,coef,1)) if weight else main
    gap=1.6*(2*j+1)+1
    corr=.6-sqrt(.36-4*coef**2)
    for shift in (0,corr):
        err=max(abs((1-weight)*u+weight*v-cexp(1j*(gap+shift)*(.05*l)))*exp(-.04*.05*l) for l,(u,v) in enumerate(zip(main,extra)))
        print('b %.3f admixture %.2f spacing shift %.7f error %.7f'%(coef,weight,shift,err))

check(abs(.6-sqrt(.36-.0004)-.00033343)<2.e-8)


for b in (0., .01, .05, .10):
    alpha=1.6-sqrt((1.6-(1+2*b))*(1.6-(1-2*b)))
    check(abs((alpha-1)-(.6-sqrt(.36-4*b*b)))<1e-14)
    print("upper-pole harmonic coefficient b=%.2f %.10f"%(b,alpha))
