from math import exp,log,expm1,isclose,fsum
def check(x,y):
    assert isclose(x,y,rel_tol=1e-9,abs_tol=1e-11),(x,y)
def g(x,z):
    return x*log(x/z)+(1-x)*log((1-x)/(1-z))
def compare(beta,p,gamma):
    z=exp(-beta)
    x=exp(-gamma)
    h=p/(p-1)
    n=1/expm1(gamma)
    ja=(n+1)*exp(-gamma/p)
    jb=n*exp(gamma/p)
    energy=p*h/4*(exp(-beta/2)*(n+1-exp(beta/p)*ja)
                  +exp(beta/2)*(n-exp(-beta/p)*jb))
    d=log((1-x)/(1-z))+(beta-gamma)*n
    t=1/p
    f=exp(-beta/2)*expm1(t*(beta-gamma))*(-expm1((1-t)*(beta-gamma)))/(4*t*(t-1))
    check(energy,f/(1-x))
    check(d,g(x,z)/(1-x))
    return energy/d
for b in (.25,1,3):
    for p in (.2,.5,.9):
        for k in (.1,.45,.9,1.1,1.7):
            compare(b,p,b*k)
v=compare(1,.25,.8)
check(v,.502494597922)
print('problem trial',v)
for z in (.1,.3,.7):
    r=[1,2,7,4,3,9,5]
    r=[a/sum(r) for a in r]
    tails=[fsum(r[i:]) for i in range(len(r))]
    lhs=fsum(a*log(a/((1-z)*z**i)) for i,a in enumerate(r))
    rhs=fsum(a*g(b/a,z) for a,b in zip(tails,tails[1:]))-r[-1]*log(1-z)
    check(lhs,rhs)
print('jumps and entropy tails passed')
