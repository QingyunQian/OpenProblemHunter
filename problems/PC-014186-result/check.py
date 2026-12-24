# SPDX-License-Identifier: Apache-2.0
from math import sqrt,cos,sin,pi,exp,tanh,fsum
# SI inputs, coupling multipliers in units of m*w0**2.
M=32
n=2*M
w0=1e10
m=1e-18
temp=0.1
hbar=1.054571817e-34
kb=1.380649e-23
def dot(x,y):
    return fsum(a*b for a,b in zip(x,y))
def modes(K):
    k=(M-1)/(n-1-M/K)
    springs=[K if j%2==0 else k for j in range(n-1)]
    assert abs(fsum(1/v for v in springs)-(n-1))<1e-11
    ev=[0,2*K]
    for a in range(1,M):
        z=sqrt(K*K+k*k+2*K*k*cos(pi*a/M))
        ev.extend((K+k-z,K+k+z))
    basis=[]
    for lam in sorted(ev):
        x=[1.]
        for j,r in enumerate(springs):
            f=springs[j-1]*(x[j]-x[j-1]) if j else 0.
            x.append(x[j]+(f-lam*x[j])/r)
        norm=sqrt(dot(x,x))
        x=[t/norm for t in x]
        for j in range(n):
            f=0.
            if j: f+=springs[j-1]*(x[j]-x[j-1])
            if j+1<n: f+=springs[j]*(x[j]-x[j+1])
            assert abs(f-lam*x[j])<1e-9
        assert all(abs(dot(x,y))<1e-9 for _,y in basis)
        basis.append((w0*sqrt(lam),x))
    print('spring ratios %.8f %.8f, band edges /w0'% (K,k),
          [round(basis[j][0]/w0,7) for j in (1,M-1,M,n-1)])
    return basis
def measure(basis,profile,width,split):
    tau=width/w0
    acceleration=split/tau**2
    projections=[dot(profile,v) for w,v in basis]
    assert abs(projections[0])<1e-11
    assert abs(dot(projections,projections)-dot(profile,profile))<1e-10
    ex=[]
    for (w,v),u in zip(basis[1:],projections[1:]):
        z=w*tau
        F=8*abs(sin(z/2)**2*sin(z))*acceleration/w
        direct=abs(sum(sign*(expj((i+1)*z)-expj(i*z)) for i,sign in
                       enumerate((1,-1,-1,1))))*acceleration/w
        assert abs(F-direct)<1e-12
        ex.append(m*(F*u)**2/(4*hbar*w*tanh(hbar*w/(2*kb*temp))))
    return (dot(projections[1:M],projections[1:M])/dot(profile,profile),
            fsum(ex[:M-1]),fsum(ex[M-1:]),exp(-fsum(ex)))
def expj(z):
    return cos(z)+1j*sin(z)
for K in [1,16]:
    basis=modes(K)
    for eta in [0,.001]:
        profile=[.01*(-1)**(j+j//2)+eta*cos(pi*(j+.5)/n) for j in range(n)]
        for width in (1.2,1.5,1.8):
            out=measure(basis,profile,width,2e-12)
            print('error',eta,'width',width,'low weight, lower and upper exponents, contrast',
                  ' '.join('%.8g'%x for x in out))
# Test force errors specified independently of the unit cell.
from random import Random
def stress(basis,K):
    width=1.5
    tau=width/w0
    acceleration=2e-12/tau**2
    sig=.01
    shifted=[sig*(-1)**(j+j//2) for j in range(n)]
    shifted=shifted[-1:]+shifted[:-1]
    print('one-pad shift K',K,'low weight, lower and upper exponents, contrast',
          ' '.join('%.8g'%x for x in measure(basis,shifted,width,2e-12)))
    rows=[]
    g=1.
    for w,v in basis[1:]:
        z=w*tau
        F=8*abs(sin(z/2)**2*sin(z))*acceleration/w
        a=m*F**2/(4*hbar*w*tanh(hbar*w/(2*kb*temp)))
        g/=(1+2*a*sig**2)**.5
        rows.append((a,v))
    # The uniform component drops out by orthogonality.
    print('iid Gaussian expected contrast %.9g'%g)
    rng=Random(20261225)
    vals=[]
    for _ in range(16384):
        u=[sig if rng.getrandbits(1) else -sig for j in range(n)]
        vals.append(exp(-fsum(a*sum(x*y for x,y in zip(v,u))**2 for a,v in rows)))
    return vals
def stats(vals):
    a=fsum(vals)/len(vals)
    se=sqrt(fsum((x-a)**2 for x in vals)/(len(vals)*(len(vals)-1)))
    print('sign sample mean %.8g, Monte Carlo SE %.4g'%(a,se))
x=stress(modes(1),1)
y=stress(modes(16),16)
stats(x)
stats(y)
stats([b-a for a,b in zip(x,y)])
