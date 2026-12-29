from math import exp,pi,sqrt,acosh
from scipy.integrate import quad
M,G=91.1876,2.4955
me,mu=.00051099895,.1056583755
gf,sw2=1.1663788e-5,.23148
a0=1/137.035999084
a=1/128.95
s=M*M
def prop(q,running):
    g=G/M
    if running:return 1/(q-M*M+1j*g*q)
    d=sqrt(1+g*g)
    return 1/(1+1j*g)/(q-(M/d)**2+1j*M*G/d**2)
for fac in [.8,.94,.999,1.,1.001,1.06,1.2]:
    assert abs(prop(fac*s,True)/prop(fac*s,False)-1)<2e-14

def born(c,e,running):
    t=-.5*s*(1-c)
    u=-.5*s*(1+c)
    gl,gr=sw2-.5,sw2
    z=4*sqrt(2)*gf*s
    def B(q,mix):
        return 4*pi*a/q+z*mix*(prop(q,running) if q>0 else 1/(q-s))
    return (sum((u*abs(B(s,g*g)+e*B(t,g*g)))**2 for g in (gl,gr))
            +2*(t*abs(B(s,gl*gr)))**2+2*e*(s*abs(B(t,gl*gr)))**2)

def I(x):
    return acosh(x)/sqrt(1-1/x**2)
def soft(c,e):
    f=me if e else mu
    k=s/(4*me*f)
    x=sqrt((1-4*me**2/s)*(1-4*f**2/s))*c
    return 2*a0/pi*(I(s/(2*me**2)-1)+I(s/(2*f**2)-1)+2*(I(k*(1-x))-I(k*(1+x)))-2)

def avg(l,h,b,e,running):
    def w(x):return born(b*x,e,running)
    val=quad(w,l,h,epsrel=1e-12)[0]
    slope=quad(lambda x:w(x)*soft(b*x,e),l,h,epsrel=1e-12)[0]/val
    return val,slope
print('lo hi soft slope log(e-/e+) soft slope log(e-/mu-)')
for i in range(20):
    lo,hi=.05*i,min(.99,.05*(i+1))
    rows=[]
    for b,e in [(1,1),(-1,1),(1,0)]:
        v,t=avg(lo,hi,b,e,True)
        u,w=avg(lo,hi,b,e,False)
        assert abs(v/u-1)<5e-14 and abs(t-w)<1e-13
        rows.append(t)
    p,q,r=rows
    assert p-q<0 and p-r>0
    print('%.2f %.2f %+.10f %+.10f'%(lo,hi,p-q,p-r))
print('Converted fixed width and running width agree.')
