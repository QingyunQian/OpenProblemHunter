"""Algebra checks independent of the optical solver. Use Python >=3.9."""
from fractions import Fraction as Q
from itertools import product

def check(D,g,k,z):
    # z is the observed real lasing detuning
    # Multiply both complex factors, in real arithmetic.
    x,y=k*g+(D-z)*z,g*(D-z)-k*z
    v=g*D/(g+k)
    outside=abs(z-v)>abs(v)
    if x==0:
        return 0,0
    sigma=y/x
    assert z*(g+k-(z-D)*sigma)==g*(D-k*sigma)
    assert (1-sigma*z/g)!=0
    assert z-v==-sigma*k*g/(g+k)*(1+(z/g)**2)/(1-sigma*z/g)
    if D==0 or x<0:
        return 0,0
    rho=abs(D)/(k+2*D**2*max(k-g,0)/(k+g)**2)
    if abs(sigma)<=rho:
        assert not outside
    if z in (0,2*v) and ((z==0 and k<=g) or (z==2*v and k>=g)):
        assert abs(sigma)==rho
    # Independent sign test using oriented rays at both endpoints
    lo,hi=sorted([Q(0),2*v])
    for boundary,is_low in [(lo,True),(hi,False)]:
        X=k*g+(D-boundary)*boundary
        Y=g*D-(g+k)*boundary
        if X<=0:
            assert (z>=lo if is_low else z<=hi)
        else:
            assert (sigma>Y/X if is_low else sigma<Y/X)==(z<lo if is_low else z>hi)
    t=D/k
    a=sigma/t
    u=z/v
    p=k/(g+k)
    assert 1-u==a*(1+t*t*p*u*(1-(1-p)*u))
    C=Q(2)
    B=1+2*C
    local=(abs(a)<=C and t*t*B*(1+B)<=Q(1,2))
    if local:
        assert abs(u)<=B and abs(u-1+a)<=C*t*t*B*(1+B)
    return 1,int(local)

if __name__=='__main__':
    cnt=right=local=edges=0
    for g,k,D in product(map(Q,[1,2,5,12]),map(Q,[1,2,5,12]),[Q(i,8) for i in range(-32,33)]+[Q(-50),Q(50)]):
        v=g*D/(g+k)
        for z in {Q(i,4) for i in range(-16,17)}|{v*Q(j,4) for j in range(-8,13)}:
            a,b=check(D,g,k,z)
            cnt+=1
            right+=a
            local+=b
        if D:
            # The extremal admissible ray must be attained.
            endpoint=2*v if k>g else Q(0)
            assert check(D,g,k,endpoint)[0]
            edges+=1
    assert local and edges
    print('rational rows',cnt,'nonzero detuning in right half-plane',right)
    print('sharp endpoints',edges,'scaled-error tests',local)
