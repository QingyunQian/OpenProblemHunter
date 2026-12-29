"""Run with Python 3 and rundec==0.7, pure QCD MS-bar. All masses in GeV."""
from math import sqrt
import rundec
R = rundec.CRunDec()
MT, MZ, CENTRAL, A5 = 162.69, 91.1876, .22431, .1180
TARGET = (MT,4.183,1.273,.0935)

def root(f,lo,hi):
    assert f(lo)*f(hi)<0
    for _ in range(54):
        m=(lo+hi)/2
        if f(m)<0: lo=m
        else: hi=m
    return (lo+hi)/2

def koide(ms):
    t,b,c,s=ms
    return ((t+b+c)/(sqrt(t)+sqrt(b)+sqrt(c))**2,
            (s+c+b)/(-sqrt(s)+sqrt(c)+sqrt(b))**2)

def calculate(l=CENTRAL,a=A5,n=5,fit=False,matching=True):
    def run(x,q,Q,nf):
        return R.AlphasExact(x,q,Q,nf,n)
    def az(x,q,nl):
        return R.DecAsDownMS(x,q,q,nl,n) if matching else x
    def zm(x,q,nl):
        return R.DecMqDownMS(1.,x,q,q,nl,n) if matching else 1.
    def mass(x,y,nf):
        return R.mMS2mMS(1.,x,y,nf,n)
    at=run(a,MZ,MT,5)
    at6=root(lambda x: az(x,MT,5)-at,.08,.13)
    def B(b):
        ab=run(at,MT,b,5)
        return mass(at,ab,5)*zm(at6,MT,5)
    b=TARGET[1] if fit else root(lambda b: b-B(b)*MT*l*l/3,3.4,4.8)
    ab=run(at,MT,b,5)
    ab4=az(ab,b,4)
    def C(c):
        ac=run(ab4,b,c,4)
        return B(b)*zm(ab,b,4)*mass(ab4,ac,4)
    c=TARGET[2] if fit else root(lambda c:c-C(c)*MT*l**3/3,1.1,1.6)
    ac=run(ab4,b,c,4)
    ac3=az(ac,c,3)
    a2=run(ac3,c,2.,3)
    S=C(c)*zm(ac,c,3)*mass(ac3,a2,3)
    s=TARGET[3] if fit else S*MT*l**4/8
    mixed=MT,b,c,s
    top=MT,b/B(b),c/C(c),s/S
    if not fit:
        assert abs(top[2]/top[1]-l)<1e-10
        assert abs(top[3]*MT/top[1]**2-9/8)<1e-10
    return top,mixed,(at6,ab,ac),(zm(at6,MT,5),zm(ab,b,4),zm(ac,c,3))

def out(label,**kw):
    top,mixed,alphas,z=calculate(**kw)
    def show(seq):
        return " ".join(f"{x:.7f}" for x in seq)
    print(label,"mixed",show(mixed[1:]),"K",show(koide(mixed)))
    if label in ("model","data"):
        print(" top",show(top[1:]),"K",show(koide(top)))
        print(" alpha",show(alphas),"zeta_m",show(z))
        print(" offsets (%)",show([100*(x/y-1) for x,y in zip(mixed,TARGET)][1:]))
out("data",fit=True)
out("model")
out("global CKM",l=.22501)
print("model light ratio, d",1/CENTRAL**2,calculate()[1][-1]*CENTRAL**2)
dt=calculate(fit=True)[0]
print("top-data ratios",dt[2]/dt[1],dt[3]*MT/dt[1]**2,dt[1]/MT)
u,v=koide(calculate()[0]),koide(calculate()[1])
print("K shift",*(x-y for x,y in zip(u,v)))
out("4-loop",n=4)
out("3-loop",n=3)
out("unit matching",matching=False)
for sign in (-1,1):
    out("lambda "+str(sign),l=CENTRAL+sign*.00085)
    out("alpha "+str(sign),a=A5+sign*.0009)
