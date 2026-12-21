"""Numerical consistency tests only. The inequalities are proved in README.md."""
from math import comb, exp, expm1, log, log1p, sqrt, isclose, factorial
from itertools import product
def F(z):
    z=abs(z)
    return z*exp(-z/2)/(-expm1(-z)) if z else 1.
def pars(eta,e,v):
    p=1-eta
    b=eta*e+p*v
    D=sqrt((1+p*e+(1+eta)*v)**2-4*eta*v*(1+v))
    c=2*p*e*(1+v)/(D+1-p*(e-v))
    f=2*p*v*(1+e)/(D+1+p*(e-v))
    ch=(1+c+v)/D
    sh=eta*v*(1+v)/((1+c+v)*D)
    assert isclose(ch-sh,1,rel_tol=1e-12)
    B,C,H=[log1p(1/x) for x in (b,c,f)]
    s=lambda x:sqrt(x*(1+x))
    a=p*s(b)*ch/(eta*s(c))
    u=p*s(b)*sh/(eta*s(f))
    A=p*(1+b)*ch/(eta*(1+c))
    U=p*(1+b)*sh/(eta*f)
    assert isclose(a*exp((B-C)/2),A,rel_tol=1e-12)
    assert isclose(u*exp((B+H)/2),U,rel_tol=1e-12)
    eps=log(H*U/(C*A))/(C+H)
    P=A*exp(eps*C)+U*exp(-eps*H)
    N=exp(-B/2)*(a*exp((.5-eps)*C)+u*exp(-(.5-eps)*H))
    t=C/(C+H)
    assert isclose(P,(A/(1-t))**(1-t)*(U/t)**t,rel_tol=1e-12)
    return B,C,H,a,u,eps,P,N
def terms(j,k,v):
    B,C,H,a,u,*_=v
    for i,l in product(range(j+1),range(k+1)):
        z=(j-k)*C-(i-l)*(C+H)
        yield comb(j,i)*comb(k,l)*a**(j+k-i-l)*u**(i+l),z
def ratio(j,k,v):
    return sum(w*F(z) for w,z in terms(j,k,v))/F((j-k)*v[0])
def mixed(m,n,r,s,v):
    return sum(w*y*F(z+x) for w,z in terms(m,n,v)
               for y,x in terms(r,s,v))/F((m+r-n-s)*v[0])
def verify():
    count=0
    for eta,e,v in product((.53,.7,.8,.94),(.002,.1,1),(.0001,.03,.4)):
        p=pars(eta,e,v)
        for m,n,r,s in product(range(4),repeat=4):
            assert isclose(mixed(m,n,r,s,p),ratio(m+r,n+s,p),rel_tol=2e-12)
            count+=1
    print('two-mode convolution checks',count)
    for e in (.008,.05,.5):
        q=e/(1+e)
        # Directly sum the KMS Gram matrix of mixed displacement derivatives.
        from collections import defaultdict
        def coeff(j,k):
            # first multiply exp(z adag/(1+e)) tau exp(zbar a/(1+e))
            # then the normal-order scalar exp(-|z|^2/(1+e))
            mat=defaultdict(float)
            for l in range(min(j,k)+1):
                r,t=j-l,k-l
                c=(e*(1+e))**((j+k)/4)*sqrt(factorial(j)*factorial(k))
                c*=(-1)**l/((1+e)**(r+t+l)*factorial(l)*factorial(r)*factorial(t))
                for m in range(90):
                    a,b=m+r,m+t
                    mat[a,b]+=c*q**(m-(a+b)/4)*sqrt((1-q)*factorial(a)/factorial(m)*factorial(b)/factorial(m))
            return mat
        mats=[coeff(j,k) for j,k in product(range(5),repeat=2)]
        for i,A in enumerate(mats):
            for j,D in enumerate(mats):
                assert abs(sum(y*D.get(idx,0) for idx,y in A.items())-(i==j))<2e-11
    print('KMS Gram entries',3*25**2)
    for eta,x in ((.6,.5),(.7,.5),(.75,.5),(.8,.5),(.8,1.),(.85,1.)):
        for v in (1e-4,1e-8):
            e=v**x
            B,C,H,a,u,w,P,N=pr=pars(eta,e,v)
            for j in range(1,14):
                for k in range(j+1):
                    R=ratio(j,k,pr)
                    if j==k:
                        bound=(a+u)**(j+k)
                    elif 0<w<.5:
                        bound=(1+exp(-1)/w)*P**j*N**k/((j-k)*B)
                    else: continue
                    assert R<=bound*(1+1e-12)
            print(f'eta {eta:.2f} alpha {x:.1f} bath {v:g} P {P:.10f} N {N:.10f} R(12,0) {ratio(12,0,pr):.9g}')
    # A fixed-j power-law witness for eta=3/5, alpha=1/2 and i/j=1/4.
    for j in range(4,85,4):
        i=j//4
        lim=comb(j,i)*(2/3)**(j-i)*(1-3*i/j)
        if lim>1:
            print('first tested term above one',j,i,lim)
            break
    assert lim>1
    for v in (1e-4,1e-8,1e-12):
        pr=pars(3/5,sqrt(v),v)
        print('witness',v,'ratio',ratio(j,0,pr))
        assert ratio(j,0,pr)>1
if __name__=='__main__':
    verify()
