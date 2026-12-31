"""Check a noncommuting pair with coherent inputs and a reversible coupling."""
from sympy import Matrix, Rational as F, I, eye, zeros, sqrt, simplify
def equal(m,n):
    assert all(simplify(t)==0 for t in m-n)
def inject(m,i,j):
    o=zeros(6,6)
    o[3*i+1:3*i+3,3*j+1:3*j+3]=m
    return o
# Rational, positive Hermitian square roots for the first loss and the second gain.
# The second pair is a rotation of a diagonal pair using a non-real unitary.
for phase in [I]:
    u=Matrix([[3,4*phase],[-4*phase.conjugate(),3]])/5
    a=[Matrix.diag(F(3,5),F(4,5)),u*Matrix.diag(F(12,13),F(24,25))*u.H]
    b=[Matrix.diag(F(4,5),F(3,5)),u*Matrix.diag(F(5,13),F(7,25))*u.H]
    for i in range(2): equal(a[i].H*a[i]+b[i].H*b[i],eye(2))
    X,Y=[m.H*m for m in a]
    assert X*Y!=Y*X and (2*X-eye(2))[0,0]<0
    W=(X+Y-eye(2)).applyfunc(simplify)
    assert W[0,0]>0 and W.det()>0
    print("swap slack leading minors",W[0,0], W.det())
    basis=[zeros(6,6) for _ in range(3)]
    kraus=[]
    for i in range(2):
        j=1-i
        basis[0][3*i,3*i]=1/sqrt(2)
        for t in range(2):
            basis[t+1][3*i+1:3*i+3,3*i]=a[i][:,t]/sqrt(2)
            basis[t+1][3*i,3*i+1:3*i+3]=b[i][:,t].T/sqrt(2)
        L=b[j]*a[i].inv()
        slack=(eye(2)-L.H*L).applyfunc(simplify)
        K=inject(L,j,i)
        K[3*j,3*i]=1
        kraus.append(K)
        # Equivalent reset using row factors of the slack
        # is evaluated directly below as a trace against this positive matrix.
        equal(a[i].H*slack*a[i],W)
        kraus.append(inject(slack,i,i))
    def channel(rho):
        out=zeros(6,6)
        for i in range(2):
            k,r=kraus[2*i:2*i+2]
            out+=k*rho*k.H
            out[3*i,3*i]+=(r*rho).trace()
        return out
    equal(sum((kraus[2*i].H*kraus[2*i]+kraus[2*i+1] for i in range(2)),zeros(6)),eye(6))
    for i,x in enumerate(basis):
        for j,y in enumerate(basis):
            assert simplify((x*y.H).trace()-int(i==j))==0
            equal(channel(x*y.H),x.T*y.conjugate())
    print("trace preservation and all 9 input matrix units passed")
print("PASS")
