"""Off-axis metric checks by differencing, C=1, 8 pi T in an orthonormal frame."""
from math import sqrt,log,exp,sin,atanh,pi
from itertools import product
def metric(r,t,s,q,ext=False):
    a=1-3*s
    u=s*sqrt(s)/r
    if ext:
        v=[-(1-2*u),1/(1-2*u),r*r,(r*sin(t))**2]
    else:
        v=[-(a+r*r),(a+2*r*r)/((1-r*r)*(a+r*r)),r*r,(r*sin(t))**2]
    z=r/sqrt(s)
    if z<=.74: return v
    if z<.92:
        bump=lambda x: exp(-1/x) if x>0 else 0.
        h=(z-.74)/.18
        q*=bump(h)/(bump(h)+bump(1-h))
    f=1-2*u
    k=(1+u*u*sin(t)**2/f)**(-q*(2+q))
    return [v[0]*f**q,v[1]*k/f**q,v[2]*k/f**q,v[3]/f**q]
def geometry(r,t,s,q,out):
    h=1.e-4*sqrt(s)
    ix=range(4)
    def met(i,j):return metric(r+i*h,t+j*h,s,q,out)
    def ch(i,j):
        v=met(i,j)
        d=[[0.]*4 for _ in ix]
        for k,u,w in ((1,1,0),(2,0,1)):
            d[k]=[(b-a)/(2*h) for a,b in zip(met(i-u,j-w),met(i+u,j+w))]
        return {(a,b,c):((c==a)*d[b][a]+(b==a)*d[c][a]-(b==c)*d[a][b])/(2*v[a])
                for a,b,c in product(ix,repeat=3)}
    v=met(0,0)
    g=ch(0,0)
    dg={}
    for k,u,w in ((1,1,0),(2,0,1)):
        P,N=ch(u,w),ch(-u,-w)
        for e in P: dg[k,e]=(P[e]-N[e])/(2*h)
    def ric(i,j):
        return (sum(dg.get((k,(k,i,j)),0)-dg.get((j,(k,i,k)),0) for k in ix)
            +sum(g[k,i,j]*g[l,k,l]-g[l,i,k]*g[k,j,l] for k,l in product(ix,repeat=2)))
    sc=sum(ric(i,i)/v[i] for i in ix)
    return [(ric(i,i)-sc*v[i]/2)/abs(v[i]) for i in ix]+[ric(1,2)/sqrt(v[1]*v[2])]
def area(s,q):
    a=s*s/(1-2*s)
    n=800
    return (1-2*s)**(-q/2)*sqrt(sum((1+a*(1-((j+.5)/n)**2))**(-q*(2+q)/2) for j in range(n))/n)
for s in [.05,.12,.25,.32,1/3-1.e-6]:
    R=sqrt(s)
    v=s/(1-s)
    k=-.5*(log(1-2*s)+2*(atanh(v)/v-1))
    h=1.e-5
    assert abs((area(s,h)-area(s,-h))/(2*h)-k)<1.e-6
    err=0.
    for t,q in product([.48,1.,pi/2],[-1.e-4,0.,1.e-4]):
        for z in [.99,1.,1.5]:
            err=max(err,*map(abs,geometry(R*z,t,s,q,True)))
        for z in [.38,.85,1.]:
            E=geometry(R*z,t,s,q,False)
            if z==1: err=max(err,abs(E[1]),abs(E[4]))
            if q==0:
                a=1-3*s
                u=(R*z)**2
                p=(1-a-3*u)/(a+2*u)
                rho=(3*a*a+3*a+7*a*u+2*u+6*u*u)/(a+2*u)**2
                err=max(err,abs(E[0]-rho),abs(E[1]-p),abs(E[2]-p),abs(E[3]-p),abs(E[4]))
            assert E[0]>max(abs(E[1]),abs(E[2]),abs(E[3]))+abs(E[4])
        for i in [0,2,3]:
            def m(x,out):return metric(x,t,s,q,out)[i]
            err=max(err,abs(m(R,True)-m(R,False)))
            def der(out):return (m(R+h,out)-m(R-h,out))/(2*h)
            err=max(err,abs(der(True)-der(False)))
    print("s, M0/C, d log RA/dq, max discrepancy",s,s*R,k,err)
    assert err<.002
print("All sampled tests passed.")
