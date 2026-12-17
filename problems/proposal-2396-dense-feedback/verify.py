"""Optional exact algebra checks for the dense feedback proof. Python 3.12, SymPy."""
from itertools import combinations_with_replacement
import sympy as s

def deriv(poly, variables, field):
    return sum(v*poly.diff(x) for v,x in zip(field,variables))

def core():
    # Direct differentiation in the two-node model before substituting the point.
    s1,s2,k,t1,t2 = z = s.symbols("s1 s2 k t1 t2")
    r = s.sqrt(2)
    K = s.Matrix([[r*s1+k,-k],[-k,r*s2+k]])
    w1,w2 = K.inv()*s.Matrix([t1,t2])
    X = (-r*w1, 0, w2-w1, 1, 0)
    Y = (0, -r*w2, w1-w2, 0, 1)
    base={t1:0,t2:0,k:0}
    br=[s.simplify((deriv(s.sympify(v),z,X)-deriv(s.sympify(u),z,Y)).subs(base))
        for u,v in zip(X,Y)]
    l,m=1/(r*s1),1/(r*s2)
    assert br[:2]+br[3:]==[0]*4 and s.simplify(br[2]-l+m)==0
    a=w2
    for _ in range(3):
        a = deriv(a,z,X)
    assert s.simplify(a.subs(base)+3*l*l*m)==0
    print("core: first bracket and third derivative PASS")

def system(h, symbolic=False):
    C,D,t = [s.Matrix(s.symbols(name+'0:'+str(h))) for name in "CDt"]
    x=tuple(C)+tuple(D)+tuple(t)
    lam = s.symbols("l0:"+str(h),positive=True) if symbolic else tuple(range(2,h+2))
    L=s.diag(*lam)
    E=s.diag(*(C+D))
    one=s.ones(h,1)
    G,H=s.zeros(h),s.zeros(h)
    params=[]
    # Parametrize by G_ii and H_ij (i<j), an invertible change for positive lambda.
    for i in range(h):
        G[i,i]=s.Symbol('g'+str(i))
        params.append(G[i,i])
        for j in range(i):
            b=s.Symbol('b'+str(i)+'_'+str(j))
            H[i,j]=H[j,i]=G[i,j]=G[j,i]=b
            params.append(b)
            H[i,i]-=b
            H[j,j]-=b
    K=H*L+L*G
    assert K==K.T and H*one==s.zeros(h,1)
    F=(C.dot(H*C)+D.dot(H*D)+t.dot(G*t))/2
    dF=[F.diff(z) for z in x]
    u=s.Symbol("u")
    Lq=L+u*K
    T=[]
    for W,eta in ((C,0),(D,1)):
        f0=W.dot(Lq*t)-eta*D.dot(one)
        f1=W.dot(Lq*D)-W.dot(Lq*E*Lq*t)
        def residual(f):
            return s.expand((f.diff(u)-deriv(f,x,dF)).subs(u,0))
        assert residual(f0)==0
        v=s.Symbol("v")
        cubic=s.expand(residual(f1).subs({z:v*z for z in x})).coeff(v,3)
        expected=W.dot(L*(s.diag(*(H*(C+D)))-G*E-E*H)*L*t)
        assert s.expand(cubic-expected)==0
        T.append(cubic)
    if symbolic:
        print("symbolic lambda, h =",h,": quadratic cancellation and cubic coefficients PASS")
        return
    # Compare the range of (A,B0) on ALL homogeneous cubics to the augmented
    # one with one extra column per independent symmetric entry.
    mon=[a*b*c for a,b,c in combinations_with_replacement(x,3)]
    fields=[tuple(L*t)+tuple(s.zeros(h,1))+tuple(L*C),
            tuple(s.zeros(h,1))+tuple(L*t)+tuple(L*D)]
    cols=[[deriv(f,x,A) for A in fields] for f in mon]
    cols += [[c.diff(u0) for c in T] for u0 in params]
    mat={}
    for j,col in enumerate(cols):
        for side,f in enumerate(col):
            for powers,val in s.Poly(f,*x).terms():
                if val: mat.setdefault((side,powers),{})[j]=val
    M=s.MutableSparseMatrix(len(mat),len(cols),{(i,j):v for i,row in
        enumerate(mat.values()) for j,v in row.items()})
    base=M[:,:len(mon)].to_DM().rank()
    aug=M.to_DM().rank()
    assert aug-base==h*(h+1)//2
    print("h =",h,"cubic rank",base,"augmented rank",aug,"gain",aug-base,"PASS")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    core()
    system(2,True)
    for h in (1,2,3,4): system(h)

