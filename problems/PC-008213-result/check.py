def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,pi
from cmath import exp
def run(d,J,D,g,T,n,share=True,s=.30,H=.001,history=False):
    # detuning D relative to continuum threshold at zero height
    h=T/n
    x=(-d/2,d/2)
    a=[(1/sqrt(2),1/sqrt(2),0j,0j)]
    B=[-1j*g*y for y in x]
    dB=[-1j*y for y in x]
    K=[]
    for k in range(n+1):
        t=h*k
        u=2*s*s+.5j*t
        base=-J**2*(2*s*s/u)**.5*exp(1j*D*t-s*s*g*g*t*t/2-1j*g*g*t**3/24)
        v=[];w=[]
        for i in x:
            for j in x:
                c=base*exp(-(i-j)**2/(4*u)-1j*g*(i+j)*t/2) if share or i==j else 0j
                v.append(c)
                w.append(c*(-s*s*g*t*t-1j*g*t**3/12-1j*(i+j)*t/2))
        K.append(tuple(v+w))
    def solve(r0,r1):
        A=1-h*B[0]/2-h*h*K[0][0]/4
        F=1-h*B[1]/2-h*h*K[0][3]/4
        b=-h*h*K[0][1]/4-1j*H*h/2
        return ((F*r0-b*r1)/(A*F-b*b),(A*r1-b*r0)/(A*F-b*b))
    p,q,u,v=a[0]
    prev=B[0]*p+1j*H*q,B[1]*q+1j*H*p,dB[0]*p,dB[1]*q
    for k in range(1,n+1):
        f0=f1=r0=r1=0j
        for j,(l,m,w,z,dl,dm,dw,dz) in enumerate(K[k:0:-1]):
            x0,x1,y0,y1=a[j]
            f0+=l*x0+m*x1; f1+=w*x0+z*x1
            r0+=l*y0+m*y1+dl*x0+dm*x1; r1+=w*y0+z*y1+dw*x0+dz*x1
            if j==0:f0*=.5;f1*=.5;r0*=.5;r1*=.5
        P,Q=solve(p+h/2*(prev[0]+h*f0),q+h/2*(prev[1]+h*f1))
        U,V=solve(u+h/2*(prev[2]+h*r0+dB[0]*P),v+h/2*(prev[3]+h*r1+dB[1]*Q))
        new=P,Q,U,V
        prev=tuple(2*(b-c)/h-f for b,c,f in zip(new,a[-1],prev))
        a.append(new)
        p,q,u,v=new
    if history:return a
    S=abs(p)**2+abs(q)**2
    b=p.conjugate()*u+q.conjugate()*v
    check(0<S<1)
    pops=4*b.real**2/(S*(1-S))
    coh=4*abs(p*v-q*u)**2/S
    return S,pops,coh,pops+coh
for d,J,D in [(7,.36,1),(7,.5,1),(10,.5,1),(10,.5,2),(4,.5,1),(7,.36,.5)]:
    def ratio(n,H=.001):
        args=d,J,D,.025,20,n
        A=run(*args,H=H)
        B=run(*args,False,H=H)
        return A[3]/B[3],A[3],B[3],A[0],A[1],A[2]
    lo,med,hi=map(ratio,[200,400,800])
    flat=ratio(400,0)
    print((d,J,D),'ratios',*(round(t[0],5) for t in (lo,med,hi,flat)),'QFI pair, S, Fpop, Fcoh',*(round(x,5) for x in hi[1:]))
    check(abs(hi[0]-med[0])<.01 and (hi[0]-1)*(flat[0]-1)>0)
    S,_,coh,_=run(d,J,D,.025,20,400,False,H=0)
    check(abs(coh/(S*(d*20)**2)-1)<.003)
    print('control survival at transit %.5f'%run(d,J,D,.025,d/sqrt(2*D),200,False,H=0)[0])

from csv import DictReader
with open("map.csv") as file:
    rows=[{k:float(v) for k,v in r.items()} for r in DictReader(file)]
check(len(rows)==384)
for r in rows:
    check(r["joint_shared"]>r["em_shared"]>0 and r["joint_control"]>r["em_control"]>0)
    check(r["delta_joint"]<.00008 and r["delta_em"]<.047 and r["norm_defect"]<.00008)
    for k in ("em","joint"):
        check(abs(r[k+"_shared"]/r[k+"_control"]-r[k+"_ratio"])<2e-5)
for H in (0,.001):
    for T,counts in zip((15,20,25),[(13,50,20,35),(23,41,13,44),(33,31,12,51)]):
        sub=[r for r in rows if r['H']==H and r['T']==T]
        check(len(sub)==64)
        found=tuple(sum(sig*(r[k+"_ratio"]-1)>max(.005,5*r["delta_"+k]) for r in sub)
                    for k in ('em','joint') for sig in (1,-1))
        check(found==counts)
        print('map counts',H,T,found)

# Real momentum quadrature independent of the two-time Gaussian reduction.
def direct(shared):
    d,J,D,g,T,n,s=10,.5,1,.025,20,800,.30
    states=run(d,J,D,g,T,n,shared,history=True)
    step=T/n
    p,q,u,v=states[-1]
    L=abs(p)**2+abs(q)**2
    W=abs(u)**2+abs(v)**2
    b=p.conjugate()*u+q.conjugate()*v
    dk=.02
    for l in range(-600,601):
        k=l*dk
        A=[0j,0j]
        B=[0j,0j]
        for j in range(n+1):
            r=states[n-j]
            t=j*step
            z=k+g*t
            w=-1j*J*step*(.5 if j in (0,n) else 1.)*(2*s*s/pi)**.25
            w*=exp(-s*s*z*z+1j*(D*t-k*k*t/2-k*g*t*t/2-g*g*t**3/6))
            for site,x in enumerate((-d/2,d/2)):
                phase=w*exp(-1j*x*z)
                val=-2*s*s*t*z-1j*(x*t+k*t*t/2+g*t**3/3)
                h=0 if shared else site
                A[h]+=phase*r[site]
                B[h]+=phase*(r[site+2]+val*r[site])
        for a,y in zip(A,B):
            L+=dk*abs(a)**2
            W+=dk*abs(y)**2
            b+=dk*a.conjugate()*y
    return 4*(W/L-abs(b/L)**2)
r=next(x for x in rows if (x['d'],x['J'],x['D'],x['T'],x['H'])==(10,.5,1.,20,.001))
for flag,key in [(True,'joint_shared'),(False,'joint_control')]:
    val=direct(flag)
    print('real momentum check',key,round(val,3),flush=True)
    check(abs(r[key]-val)<.002)

# Acceleration sweep. Check the fine slices, broad survey, survival and
# population decompositions, and agreement with the earlier map at g=.025.
from collections import Counter
with open("force.csv") as f:
    frows=[{k:float(v) for k,v in r.items()} for r in DictReader(f)]
check(len(frows)==514)
for a in frows:
    check(a['T']==20 and a['H']==.001)
    for h in ('shared','control'):
        check(0<a['S'+h]<1 and 0<=a['pop_'+h]<=a['F'+h])
    check(abs(a['Fshared']/a['Fcontrol']-a['ratio'])<1.e-8)
fine,broad=frows[:322],frows[322:]
def label(a,floor):
    if abs(a['ratio']-1)<=max(floor,5*abs(a['ratio']-a['medium'])):return '?'
    return '+' if a['ratio']>1 else '-'
for D in (1,2):
    s=[x for x in fine if x['D']==D]
    check([v['g'] for v in s]==[i/4000 for i in range(161)])
    check(all((x['d'],x['J'],x['n'])==(10,.5,1600) for x in s))
    check(max(abs(v['medium']-v['ratio']) for v in s)<(.000354 if D==1 else .000060))
    check(s[0]['pop_shared']==s[0]['pop_control']==0)
    sign=''.join(label(a,.0001) for a in s)
    check(sign==('+'*138+'-'*23 if D==1 else '-'*115+'+'*46))
    print('D',D,'g in 0,.0125,.025,.04',*[round(s[k]['ratio'],6) for k in (0,50,100,160)])
    print('adjacent switch',[(a['g'],b['g']) for a,b in zip(s,s[1:]) if (a['ratio']-1)*(b['ratio']-1)<0])
key=lambda a:(a['d'],a['J'],a['D'])
lookup={key(v):v for v in rows if v['T']==20 and v['H']==.001}
check(len(lookup)==64)
for i,g in enumerate([.0125,.025,.04]):
    z=broad[i::3]
    check(all(v['g']==g and v['n']==800 for v in z))
    check([key(a) for a in z]==list(lookup))
    cnt=Counter(label(a,.005) for a in z)
    observed=tuple(cnt[k] for k in '+-?')
    check(observed==[(15,49,0),(23,41,0),(27,36,1)][i])
    print('g',g,'cross-section (+,-,?)',observed)
    if i==1:
        for a in z:check(abs(lookup[key(a)]['em_ratio']-a['ratio'])<.00000051)
patterns=Counter(''.join(label(a,.005) for a in broad[j:j+3]) for j in range(0,192,3))
check(patterns['-+-']==5 and patterns['+++']==3 and patterns['---']==19)
print('patterns',sorted(patterns.items()))
# At fixed nominal g the two analyzing vectors are frozen during differentiation.
def inner(x,y):return sum(p.conjugate()*q for p,q in zip(x,y))
def measurement(x,v):
    S=inner(x,x).real
    b=inner(x,v)
    dx=[q-p*b/S for p,q in zip(x,v)]
    r=sqrt(inner(dx,dx).real)
    p0=1-S
    info=(-2*b.real)**2/p0
    for sign in (-1,1):
        u=[(p/sqrt(S)+sign*q/r)/sqrt(2) for p,q in zip(x,dx)]
        c=inner(u,x)
        deriv=2*(c.conjugate()*inner(u,v)).real
        info+=deriv**2/abs(c)**2
    return info
worst=0.
for D in [1,2]:
    for g in [.0125,.025,.04]:
        for shared in [True,False]:
            arg=lambda z:run(10,.5,D,z,20,400,share=shared,history=True)[-1]
            h=1e-6
            x0,x1=arg(g-h),arg(g+h)
            vals=arg(g)
            x,v=vals[:2],vals[2:]
            finite=[(a-b)/(2*h) for a,b in zip(x1,x0)]
            err=max(abs(q-p) for q,p in zip(finite,v))/max(map(abs,v))
            check(err<2e-7)
            worst=max(err,worst)
            info=measurement(x,v)
            check(abs(info/run(10,.5,D,g,20,400,share=shared)[3]-1)<2e-12)
            mirror=arg(-g)
            check(max(abs(mirror[k]-(-1 if k>1 else 1)*vals[k^1]) for k in range(4))<1e-8)
            q=next(a for a in fine if a['g']==g and a['D']==D)
            target=next(a for a in broad if a['g']==g and key(a)==(10,.5,D))
            check(abs(q['coarse']-target['medium'])<1e-8)
            if shared:
                ctrl=run(10,.5,D,g,20,400,share=False)[3]
                check(abs(info/ctrl-q['coarse'])<1e-8)
print('12 tangent, projective Fisher information and reflection tests passed')
