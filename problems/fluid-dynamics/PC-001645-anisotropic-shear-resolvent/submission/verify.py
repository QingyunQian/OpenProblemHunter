"""Cross-check the resolvent, asymptotic constants and SO(3) coefficients."""
from math import pi,sinh,cosh,sin,cos,sqrt,log,exp,fsum,gamma

def solve(nu,w,M):
    # elimination in the even tridiagonal Fourier system
    diagonal=[nu*(1+n*n)-1j*cosh(w) for n in range(M+1)]
    T=diagonal[:]
    for n in range(M,0,-1):
        T[n-1]+=(.5 if n==1 else .25)/T[n]
    r=[1/T[0]]
    for n in range(1,M+1):
        r.append(-.5j*r[-1]/T[n])
    err=max(abs(z*diagonal[n]+.5j*(r[abs(n-1)]+(r[n+1] if n<M else 0))-(n==0))
            for n,z in enumerate(r))
    assert err<5e-8
    H1=fsum(abs(z)**2*(1+n*n)*(2 if n else 1) for n,z in enumerate(r))
    assert abs(nu*H1-r[0].real)<1e-7*max(1,abs(r[0].real))
    return r,H1

for d in (1/8,1/32,1/128):
    for w in (d/4,d,4*d):
        R,H1=solve(d**4,w,round(9/d))
        print('delta, w, w^5 norm_H1^2, w^3 norm^2:',d,w,'%.6g'%(w**5*H1),'%.6g'%(w**3*(2*sum(abs(z)**2 for z in R)-abs(R[0])**2)))
R,_=solve(1e-15,.17,250)
assert max(abs(x-1j*exp(-.17*k)/sinh(.17)) for k,x in enumerate(R))<1e-8

def kernel(w,h):
    # 2*(autocorrelation(0)-autocorrelation(h)), stable near zero
    return 2*cosh(w)/sinh(w)**3 * sin(h/2)**2/(sinh(w)**2+sin(h/2)**2)
def quadrature(a,h):
    # integrate in log w
    s=.002
    return s*fsum(w**(a+3)*kernel(w,h) for j in range(30000) for w in (exp(-s*(j+.5)),))
for a in (.5,1.,1.5):
    c=pi*2**(-a)/sin(pi*a/2)
    errors=[]
    for h in (1e-3,1e-6,1e-9):
        errors.append(abs(quadrature(a,h)/(c*h**a)-1))
    assert errors[-1]<1e-4 and errors[-1]<errors[0]
    print('exponent',a,'relative small-r errors',*('%.4g'%x for x in errors))
    n=50000
    angles=[(i+.5)*2*pi/n for i in range(n)]
    F=fsum(abs(cos(x))**a for x in angles)/n
    D=fsum(abs(cos(x))**a*cos(2*x) for x in angles)/n
    J=lambda j:fsum(z**j*(1-z*z)**(a/2) for i in range(n) for z in ((i+.5)/n,))/n
    assert abs(D/F-a/(a+2))<2e-6
    assert abs(3*J(4)/J(2)-1-(4-a)/(5+a))<2e-6
    print('azimuthal ratio, polar ratio',round(D/F,7),round(3*J(4)/J(2)-1,7))
