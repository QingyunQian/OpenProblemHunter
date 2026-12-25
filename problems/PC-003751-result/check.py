def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,exp
def run(P,R,K=4,N=144,rel=.002,g=.061,k=.16,d=.04,y=.12):
    # blocks G, H, E, V and Im rho(E,n;V,n+1), one block per factorial derivative
    L=5*(K+1)
    S=3*L
    A=[]
    def add(i,j,x):A.append((i,j,x))
    for m in range(3):
        for n in range(K+1):
            i=m*L+5*n
            for a,b,h in [(0,1,P),(3,1,R),(1,2,y),(3,0,rel)]:
                add(i+b,i+a,h);add(i+a,i+a,-h)
            for a in range(4):
                if n:
                    add(i+a,i+a,-k*n)
                    add(i+a-5,i+a,k*n)
                    if m:add(i+a-5,i+a-L,k*n*m)
            if n<K:
                j=i+4
                h=g*sqrt(n+1)
                add(i+2,j,-2*h);add(i+8,j,2*h)
                add(j,i+2,h);add(j,i+8,-h)
                add(j,j,-d-(R+rel)/2-k*(n+.5))
                if n:
                    add(j-5,j,k*sqrt(n*(n+1)))
                    if m:add(j-5,j-L,k*m*sqrt(n*(n+1)))
    def step(a):
        v=[0.]*S
        for i,j,w in A:v[i]+=w*a[j]
        return v
    def shift(a,f,h):return [x+y*h for x,y in zip(a,f)]
    h=120/N
    a=[1.]+[0.]*(S-1)
    for _ in range(N):
        f=step(a);b=step(shift(a,f,h/2));c=step(shift(a,b,h/2));t=step(shift(a,c,h))
        a=[x+h/6*(p+2*q+2*r+s) for x,p,q,r,s in zip(a,f,b,c,t)]
    mean=f2=tr=0
    for n in range(K+1):
        for j in range(4):
            i=5*n+j
            count=n+int(j in (1,2))
            tr+=a[i]
            mean+=a[L+i]+count*a[i]
            f2+=a[2*L+i]+2*count*a[L+i]+count*(count-1)*a[i]
    check(abs(tr-1)<1e-10)
    corr=f2/mean**2
    return mean,corr,1+.6**2*(corr-1)

for i in range(8):
    wl=520+10*i
    P=.0004*(.0035/.0004)**(i/7)
    args=P,.00125
    lo=run(*args,4,144)
    hi=run(*args,7,288)
    eq=run(P,P)
    off=run(P,0)
    print(wl,*['%.6f'%v for v in hi],'equal %.5f off %.5f'%(eq[1],off[1]))
    check(max(abs(a-b) for a,b in zip(lo,hi))<1e-5)
    if i==0:check(abs(hi[1]-1.45)<.5 and abs(hi[2]-1.28)<.22)
    if i==7:check(abs(hi[1]-.4)<.5 and abs(hi[2]-.61)<.18)
for r in [.0011,.0014]:
    for p in [.0004,.0035]:
        a=run(p,r)
        print(p,r,'signal %.6f raw %.6f'%a[1:])

for hbg in (12.5,15,17.5,25,30,35):
    for rate in ([.00125,.0036] if hbg<=17.5 else [.00125]):
        for p in (.0004,.0035):
            lo=run(p,rate,4,144,g=hbg/658.2119569)
            hi=run(p,rate,7,288,g=hbg/658.2119569)
            check(max(abs(x-y) for x,y in zip(lo,hi))<1e-5)
            print('hbar_g',hbg,'R',rate,'P',p,'mean %.7f signal %.7f observed %.7f'%hi)
