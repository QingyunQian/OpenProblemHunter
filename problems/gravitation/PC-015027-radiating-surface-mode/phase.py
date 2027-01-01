"""Radiative Robin surface example. Python 3, NumPy and SciPy.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 phase.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lpmv, gammaln
from numpy.polynomial.chebyshev import chebfit,chebval,chebpts1
from numpy.polynomial.legendre import leggauss
pi=np.pi
h=1.5
O=.05
w0=.1
def model(lmax,nodes,outer,tol):
    s=chebpts1(nodes)
    om=O+.004*s
    l,m=np.array([(l,m) for l in range(2,lmax+1) for m in range(1,l+1)]).T
    l=l[:,None];m=m[:,None]
    even=(l+m)%2==0
    L=l*(l+1);b=L-2;n=b/2;w=m*om
    r=om**(-2/3);f=1-2/r;U=(1-3/r)**(-.5);D=b+6/r
    norm=np.sqrt((2*l+1)/(4*pi)*np.exp(gammaln(l-m+1)-gammaln(l+m+1)))
    Y=norm*lpmv(m,l,0.)
    Yt=norm*(l+m)*lpmv(m,l-1,0.)
    Q=-8*pi*f*U/r**2*Y
    flat=8*pi*U*om**2*Y
    sharp=32*pi*r**2*U*om**2*(L/2-m*m)*Y/(L*b)
    Pt=-16*pi*f*U*om/L*Yt
    H=b*(b-2)+12*(b-3)/r+84/r**2
    coef=4/(L*D)
    A=np.where(even,-sharp/r+2/(L*D)*(2*r*f*flat+r*H/D*Q)
            +coef*((2*r-2)+6*f/D)*Q,2*Pt/b)
    B=np.where(even,coef*r**2*Q,2*Pt*r/(b*f))
    def potential(t):
        return (1-2/t)*np.where(even,2*(n*n*(n+1)+3*n*n/t+9*n/t**2+9/t**3)
                                /(t*t*(n+3/t)**2),(L-6/t)/t**2)
    def ode(F,start,end,y):
        a=solve_ivp(F,(start,end),np.array(y).ravel(),method="DOP853",rtol=tol,atol=tol/30)
        assert a.success
        return a.y[:,-1].reshape(-1,*w.shape)
    def lf(t,y):
        a,c,u,v=y.reshape(4,*w.shape)
        R=5+(r-5)*t
        g=(r-5)/(1-2/R);P=potential(R)-w*w
        return (np.array([c,P*a,v,P*u])*g).ravel()
    ones=np.ones_like(w);z=ones*0
    v,vp,u,up=ode(lf,0,1,[ones,z,z,ones])
    C=A*u+B*up
    J=A*v+B*vp+h*C
    # r^2 V/f series. W = exp(-i omega x) times outgoing solution.
    V=[]
    for j in range(21):
        num=[2*n*n*(n+1),6*n*n,18*n,18][j] if j<4 else 0
        prev=(6*n*V[-1] if j>=1 else 0)+(9*V[-2] if j>=2 else 0)
        V.append(np.where(even,(num-prev)/(n*n),[L,-6][j] if j<2 else 0))
    coeff=[ones]
    for j in range(20):
        a=j*(j+1)*coeff[j]-sum(V[i]*coeff[j-i] for i in range(j+1))
        if j:a-=2*(j-1)*(j+1)*coeff[j-1]
        coeff.append(a/(2j*w*(j+1)))
    R=5+outer/w
    y0=sum(a*R**(-j) for j,a in enumerate(coeff))
    t0=-(1-2/R)*sum(j*a*R**(-j-1) for j,a in enumerate(coeff))
    def inward(t,y):
        a,c=y.reshape(2,*w.shape)
        R=5+t/w
        return (np.array([c,potential(R)*a-2j*w*c])/(w*(1-2/R))).ravel()
    ur,up=ode(inward,outer,0,[y0,t0])
    Dr=up+(1j*w-h)*ur
    Z=ur/Dr
    F=L*b*w*w/(32*pi)*abs(J/Dr)**2
    # The even quadrupole with m=2 is row 1.
    z=Z[1];c=C[1]/J[1]
    assert np.all(z.imag<0)
    print('lmax nodes outer tol',lmax,nodes,outer,tol,
          'Wronskian error 22',np.max(abs(-z.imag*abs(Dr[1])**2/w[1]-1)))
    print("other flux min and max last shell",np.delete(F,1,axis=0).sum(axis=0).min(),F[l[:,0]==lmax].sum(axis=0).max())
    p=chebfit(s,np.stack([np.delete(F,1,axis=0).sum(axis=0),F[1],z.real,-z.imag,c],axis=-1),nodes-1)
    def terms(x):return chebval((x-O)/.004,p)
    return terms

def W(x):
    u=x**(2/3)
    return 2*u*(1-6*u)/(3*(1-3*u)**1.5)
def profile(T,k,ng):
    B,F,b,y,c=T(O);A=(b+c)/y;F0=B+F
    d=F*A/F0;ss=np.sqrt(B/F0*(1+F*A*A/F0))
    def P(z):return d*np.log((z-d)**2+ss**2)+(1+d*d-ss*ss)/ss*np.arctan((z-d)/ss)
    def evaluate(x):
        B,F,b,y,c=T(x)
        def flux(u):return B+F*((u-k*k*c)**2/((u+k*k*b)**2+(k*k*y)**2))
        return flux(w0*w0-4*x*x),flux(w0*w0)
    center=np.sqrt(w0*w0+k*k*b)/2
    width=k*k*y/(4*w0)
    z,wt=leggauss(ng)
    def integrate(a,b):
        zs=center+width*np.r_[0,2.**np.arange(-4,40),-2.**np.arange(-4,40)]
        ends=np.sort(np.r_[a,zs[(zs>a)&(zs<b)],b])
        x=((ends[:-1]+ends[1:])[:,None]+np.diff(ends)[:,None]*z)/2
        u,v=evaluate(x)
        w=W(x)*wt*np.diff(ends)[:,None]/2
        return np.array([(w/u).sum(),(w*(v-u)/u/v).sum()])
    def offset(z):return np.sqrt(w0*w0+k*k*(b-z*y))/2
    calc=integrate(offset(5.),offset(-5.))[1]
    approx=width*W(O)/F0*(P(5.)-P(-5.))
    x=np.r_[np.linspace(.046,.054,5000),center+width*np.linspace(-40,40,12001)]
    rate=np.max(evaluate(x)[0]*4*x/W(x))
    print('k, b y C/J, A, B F, center, Gamma, max |2 Omega_dot|/q, qcrit',k,b,y,c,A,B,F,center,2*width,rate,(2*width)**2/rate)
    print('z=5 to -5 qDelta, expansion, relative difference',calc,approx,approx/calc-1)
    if k==.003:
        for x in [.046,.048,offset(5.),center,offset(-5.),.050,.052,.054]:
            print('Omega, qPhi, qDelta, Fd, Fs',*['%.11g'%v for v in (x,*integrate(.046,x),*evaluate(x))])
for args in [(7,11,110,2.e-10),(10,15,170,2.e-11),(13,19,230,5.e-12)]:
    T=model(*args)
    for k in [.003,.001,.0003]:
        profile(T,k,args[1]+12)
