# SPDX-License-Identifier: Apache-2.0
"""Direct quadrature of the real LS equation including both unphysical intervals."""
import mpmath as mp
from scipy.special import roots_legendre

mp.mp.dps=68
I,pi=mp.j,mp.pi
m,E=mp.mpf(1),mp.mpf(4)
s=E*E
k=mp.sqrt(s/4-m*m)
v=2*k/E
L,R=(1-v)/2,(1+v)/2
nu=mp.mpf(1)/3
lam=2*mp.tan(pi*nu/2)/pi
sn=mp.sin(pi*nu)
B=mp.exp(I*pi*nu)*((E+2*m)/(E-2*m))**(1+nu)
x,a=mp.mpf(2)/5,1
def Q(y):
    return mp.sqrt(s*y*(1-y)-m*m)

def basis(y,b):
    q=b*Q(y)
    M=m*(1-2*y)
    W=mp.log((M-I*q)/(M+I*q))/(2*I)
    if y>mp.mpf(".5"):
        W-=b*pi
    ph=(1+nu)*W+(pi*nu if b==1 else 0)
    return ((1-2*y)/v,-q/k,ph,1/mp.sqrt(2*s*y*(1-y)))

ca,sa,pha,na=basis(x,a)
p=a*Q(x)
res=8*I*p*na**2*sn

literal=False
def amp(y,b):
    cb,sb,phb,nb=basis(y,b)
    cot=(1+ca*cb+sa*sb)/(sb*ca-cb*sa)
    return na*nb*mp.exp(I*(pha-phb))*(-4*I*E*sn)*(cot-I*((1+B)/(1-B) if literal else (1-B)/(1+B)))

def rhs_kernel(y,b,z,c):
    q,l=b*Q(y),Q(z)
    Y,Z=y*(1-y),z*(1-z)
    return -lam/(4*I*l)*(m*((1-z)/y+z/(1-y))+I*(c*l+q*Z/Y)/(z-y))

def source(y,b):
    q=b*Q(y)
    Y,X=y*(1-y),x*(1-x)
    return -2*sn/s*(m*(1/(x*y)+1/((1-x)*(1-y)))+I*(p/X+q/Y)/(x-y))

def quadrature(order):
    records=[]
    h,w=roots_legendre(order)
    for r,d in zip(h,w):
        u=(1+mp.mpf(float(r)))/2
        dz=mp.mpf(float(d))/2
        z=L*(1-(1-u**6)**2)
        jac=L*12*u**5*(1-u**6)
        for t,jacobian in [(z,jac),(1-z,jac),
                         (L+(R-L)*mp.sin(pi*u/2)**2,(R-L)*pi*mp.sin(pi*u)/2)]:
            records.append((t,dz*jacobian,amp(t,1),amp(t,-1)))
    return records

def test(y,b,records):
    # Subtract the two simple principal parts before integrating and restore PV logs.
    A=rhs_kernel(y,b,x,a)*res
    B=-lam*b*amp(y,b)/2
    integral=mp.fsum(dz*(rhs_kernel(y,b,z,1)*U+rhs_kernel(y,b,z,-1)*V
                      -A/(z-x)-B/(z-y)) for z,dz,U,V in records)
    integral+=A*mp.log((1-x)/x)+B*mp.log((1-y)/y)
    return abs((source(y,b)+integral)/amp(y,b)-1)

for order in (36,64):
    data=quadrature(order)
    errors=[test(y,b,data) for y in (L/2,mp.mpf(".62"),1-L/2) for b in (1,-1)]
    print("nodes per interval",order,"max relative LS defect",mp.nstr(max(errors),4))
    assert max(errors)<mp.mpf("1e-8")
for pt,sign in [(L,-1),(R,1)]:
    y=pt-sign*mp.mpf("1e-28")
    ratio=amp(y,1)/amp(y,-1)
    err=abs(ratio-mp.exp(sign*I*pi*nu))
    print("endpoint",sign,"phase defect",mp.nstr(err,4))
    assert err<mp.mpf("1e-11")
literal=True
data=quadrature(64)
errors=[test(y,b,data) for y in (L/2,mp.mpf(".62"),1-L/2) for b in (1,-1)]
print("literal (1+B)/(1-B), max relative LS defect",mp.nstr(max(errors),4))
assert max(errors)>mp.mpf("0.5")
# Repeat for opposite incoming transverse sign and negative physical coupling.
nu=-mp.mpf(2)/5
lam=2*mp.tan(pi*nu/2)/pi
sn=mp.sin(pi*nu)
B=mp.exp(I*pi*nu)*((E+2*m)/(E-2*m))**(1+nu)
a=-1
ca,sa,pha,na=basis(x,a)
p=a*Q(x)
res=8*I*p*na**2*sn
literal=False
for order in (48,80):
    data=quadrature(order)
    errors=[test(y,b,data) for y in (L/2,mp.mpf(".62"),1-L/2) for b in (1,-1)]
    print("opposite sign, nodes",order,"max relative LS defect",mp.nstr(max(errors),4))
    assert max(errors)<mp.mpf("1e-8")

# The massless contour consists only of the two semicircles.
m=mp.mpf(0)
k=E/2
v=mp.mpf(1)
L,R=mp.mpf(0),mp.mpf(1)
def basis(y,b):
    W=-b*pi/2
    ph=(1+nu)*W+(pi*nu if b==1 else 0)
    return (1-2*y,-b*Q(y)/k,ph,1/mp.sqrt(2*s*y*(1-y)))
def circle(order):
    out=[]
    h,w=roots_legendre(order)
    for r,d in zip(h,w):
        u=(1+mp.mpf(float(r)))/2
        z=mp.sin(pi*u/2)**2
        jac=mp.mpf(float(d))*pi*mp.sin(pi*u)/4
        out.append((z,jac,amp(z,1),amp(z,-1)))
    return out
for a,nu in [(1,mp.mpf(1)/3),(-1,-mp.mpf(2)/5)]:
    lam=2*mp.tan(pi*nu/2)/pi
    sn=mp.sin(pi*nu)
    B=mp.exp(I*pi*nu)
    ca,sa,pha,na=basis(x,a)
    p=a*Q(x)
    res=8*I*p*na**2*sn
    data=circle(72)
    err=max(test(mp.mpf(y),b,data) for y in (".1",".62",".83") for b in (1,-1))
    seam=max(abs(amp(y,1)/amp(y,-1)+1) for y in (mp.mpf("1e-28"),1-mp.mpf("1e-28")))
    print("massless, sign",a,"max relative LS defect",mp.nstr(err,4),
          "seam defect",mp.nstr(seam,4))
    assert err<mp.mpf("1e-9") and seam<mp.mpf("1e-10")
