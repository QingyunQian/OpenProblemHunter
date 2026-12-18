"""Independent unscaled tensor test. No fixed-point root is used.
Build every real scalar Yukawa matrix, check Eq. 33 componentwise.
Recover quartic running on arbitrary backgrounds via the mass supertrace.
Tiny ranks here serve only as algebra tests of the displayed terms.
"""
import numpy as np
from itertools import product
rng=np.random.default_rng(7100)
def generators(d):
    for i in range(d):
        for j in range(i):
            u=np.zeros((d,d),complex)
            u[i,j]=.5
            yield u+u.T
            yield 1j*(u-u.T)
        if i:
            yield np.diag([1]*i+[-i]+[0]*(d-1-i))/np.sqrt(2*i*(i+1))
for N,M,n in [(3,2,3),(4,3,2),(5,3,3)]:
    a,b,y,h=.37,.42,.21,.34
    u,v,z,p=.19,-.03,.14,.12
    CN=(N*N-1)/(2*N)
    CM=(M*M-1)/(2*M)
    shapes=[(N,M),(M,),(n,N),(n,N)]
    cursor=0
    blocks=[]
    for s in shapes:
        new=cursor+int(np.prod(s))
        blocks.append(np.arange(cursor,new).reshape(s))
        cursor=new
    Q,V,L,R=blocks
    cn=np.zeros(cursor)
    cm=np.zeros(cursor)
    for i in (Q,L,R):cn[i]=CN
    for i in (Q,V):cm[i]=CM
    # Uncoupled Weyl fields have vanishing Yukawa rows and can be omitted.
    t=n*n+N
    def fields(x):
        w=(x[:t]+1j*x[t:])/np.sqrt(2)
        return w[:n*n].reshape(n,n),w[n*n:]
    def mass(x):
        S,H=fields(x)
        W=np.zeros((cursor,cursor),complex)
        for i,j in product(range(n),repeat=2):
            W[L[i],R[j]]=np.sqrt(y)*S[i,j]
        for i in range(N):W[Q[i],V]=np.sqrt(h)*H[i]
        return W+W.T
    E=np.eye(2*t)
    Y=np.array([mass(e) for e in E])
    D=Y.conj().transpose(0,2,1)
    F=sum(D@Y)
    G=np.einsum('aij,bij->ab',Y.conj(),Y).real
    C=np.diag(cn*a+cm*b)
    errors=[]
    for i,X in enumerate(Y):
        B=.5*(F.T@X+X@F)+2*sum(Y@D[i]@Y)+np.einsum('a,aij->ij',G[i],Y)-3*(C@X+X@C)
        coeff=(N+n)*y-6*CN*a if i%t<n*n else (M+(N+1)/2)*h-3*CN*a-6*CM*b
        errors.append(abs(B-coeff*X).max())
    errors.append(abs(np.trace(np.diag(cn)@F)/(N*N-1)-n*n*y-M*h/2))
    errors.append(abs(np.trace(np.diag(cm)@F)/(M*M-1)-N*h))
    def quartics(x):
        S,H=fields(x)
        P=S.conj().T@S
        d,e=P.trace().real,np.vdot(H,H).real
        return np.array([(P@P).trace().real,d*d,e*e,d*e])
    def potential(x):return quartics(x)@[u,v,z,p]
    d1=8*n*u*u+24*u*v+4*N*y*u-2*N*y*y
    d2=(4*n*n+16)*v*v+16*n*u*v+12*u*u+4*N*y*v+N*p*p
    d3=4*(N+4)*z*z+4*M*h*z-2*M*h*h-12*CN*a*z+(3*N/4+.75-3/N+1.5/N**2)*a*a+n*n*p*p
    d4=p*(2*N*y+2*M*h-6*CN*a+4*(N+1)*z+4*(n*n+1)*v+8*n*u+4*p)
    ex=[]
    for k in range(4):
        x=rng.normal(size=2*t)
        def second(d):
            return potential(x+d)+potential(x-d)-2*potential(x)-2*potential(d)
        vals=np.array([second(e) for e in E])
        ms=np.array([[.5*(second(i+j)-v1-v2) for i,v1 in zip(E,vals)] for j,v2 in zip(E,vals)])
        S,H=fields(x)
        l=np.array([g.conj()@H for g in generators(N)])
        mg=2*a*(l.conj()@l.T).real
        mf=mass(x).conj().T@mass(x)
        wave=np.diag(G).copy()
        wave[np.arange(2*t)%t>=n*n]-=3*CN*a
        # Odd Richardson difference cancels third derivative.
        q=x*wave
        def odd(delta):return (potential(x+delta*q)-potential(x-delta*q))/(2*delta)
        value=.5*np.sum(ms*ms)+1.5*np.sum(mg*mg)-np.trace(mf@mf).real+(4*odd(.5)-odd(1))/3
        target=quartics(x)@[d1,d2,d3,d4]
        ex.append(abs(value-target)/(1+abs(target)))
    print("N M n",N,M,n,"Yukawa and gauge trace error",max(errors),"relative quartic error",max(ex))
    if max(errors)>1.e-10 or max(ex)>1.e-9:raise ArithmeticError
