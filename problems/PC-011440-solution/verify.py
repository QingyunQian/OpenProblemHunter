"""Run with Python 3 and SymPy, using no floating-point constants."""
from sympy import I, Matrix, Rational as Q, eye, zeros

def z(a, b):
    return Q(a) + I*Q(b)

diag = "0.39433196722500463 0.08979326112974952 0.08886298939962693 0.42701178224561886".split()
upper = [
    z("0.004063527194669355", "0.011814846261924255"),
    z("-0.018455908278113917", "-0.0035099174111995275"),
    z("0.31320663947255156", "-0.034383852546323104"),
    z("-0.0006089441954363349", "-0.010418163316369543"),
    z("0.01382540917454235", "-0.012206421234440292"),
    z("-0.0050651520542264504", "-0.012240162478548458"),
]
T = zeros(4)
it = iter(upper)
for i in range(4):
    T[i,i] = Q(diag[i])
    for j in range(i+1,4):
        T[i,j] = next(it)
        T[j,i] = T[i,j].conjugate()
rho = T/T.trace()
v = Q(6919, 10000)
a, b, c, d = (Q(x, 100000) for x in (91951, -1577, 3035, -5179))
q = a*a+b*b+c*c+d*d
U = Matrix([[a+I*d, c+I*b], [-c+I*b, a-I*d]])
w = U.reshape(4,1)
R = (rho-v*w*w.H/2-(1-v)*q*eye(4)/4).expand()
S = Matrix(4,4,lambda i,j: R[i//2*2+j%2, j//2*2+i%2])
def require(t):
    if not t:
        raise ArithmeticError("certificate failed")
require(v*Q("1.4452157418528") < 1)
print("v * upper bound =", v*Q("1.4452157418528"))
require(T == T.H and T.trace() > 0 and 0 < q < 1)
require((U*U.H).expand() == q*eye(2) and R.trace()==1-q)
print("trace =", T.trace())
print("weight =", q)
for label, M in [("residual",R), ("partial transpose",S)]:
    require(M == M.H)
    B = M-eye(4)/10000
    minors = [B[:k,:k].det(method="berkowitz").expand() for k in range(1,5)]
    require(all(x.is_Rational and x>0 for x in minors))
    require(all(x > Q(1, 10**k) for x,k in zip(minors,(2,4,6,9))))
    print(label, "strict shifted minor bounds verified")
print("Short certificate passed")

# Extended certificate in robustness.md.
from sympy import kronecker_product as kron

J=eye(4)
def pt(M):
    return Matrix(4,4,lambda i,j:M[2*(i//2)+j%2,2*(j//2)+i%2])

def dep(M,side):
    K=M if side==0 else swap*M*swap
    out=kron(eye(2)/2,K[:2,:2]+K[2:,2:])
    return out if side==0 else swap*out*swap

swap=J[:,[0,2,1,3]]
def pd(M):
    M=M.expand()
    require(M==M.H)
    for j in range(1,M.rows+1):
        t=M[:j,:j].det(method="berkowitz").expand()
        require(t.is_Rational and t>0)

def prod(M,N):
    return (M.H*N).trace().expand()

def n2(M):
    return prod(M,M)

def line(x):
    return (x*x.H/n2(x)).expand()

def source(p,v):
    a,b,c,d=map(Q,p.split())
    U=Matrix([[a+I*d,c+I*b],[-c+I*b,a-I*d]])
    q=a*a+b*b+c*c+d*d
    require(0<q<1 and (U*U.H).expand()==q*eye(2))
    W=(v*line(U.reshape(4,1))+(1-v)*J/4).expand()
    return q,U,W

def vec(s):
    z=list(map(Q,s.split()))
    return Matrix([z[i]+I*z[i+1] for i in range(0,8,2)])

def support(D,v,U):
    # In row-major vectorization, choose a traceless local term on
    # the qubit whose marginal is fixed. Test the two LMIs exactly.
    require(D==D.H and prod(D,J)>0)
    for i in range(2):
        T=(v*D+(1-v)*dep(D,i)).expand()
        V=(T*U.reshape(4,1)).reshape(2,2).expand()
        M=(V*U.H if i==0 else (U.H*V).T)
        M=((M+M.H)/(U*U.H).trace().expand()).expand()
        Y=(M-M.trace()*eye(2)/2).expand()
        require(Y==Y.H and Y.trace()==0)
        pd(T-(kron(Y,eye(2)) if i==0 else kron(eye(2),Y)))

lo=Q('0.69114452347')
hi=Q('0.69114452348')
q,U,A=source('0.92001344425576 -0.015790072133665 0.030362408249759 -0.051810691124097',hi)
pd(rho-q*A)
pd(pt(rho-q*A))
p1=line(vec('0.354986077920637 0.376304687876782 0.068493957404266 0.505858614715867 0.634927979918999 0 -0.105628809576212 -0.239800585872549'))
p2=pt(line(vec('0.024819822813051 0.051098511940237 -0.675569352294195 0.022634894331031 0.720641325454894 0 0.003070609400879 0.143294388155877')))
lam=Q('0.7118000081917')
require(0<lam<1)
D=(lam*p1+(1-lam)*p2).expand()
require(prod(D,rho)<0)
support(D,lo,U)
print('Werner visibility threshold strictly between',lo,hi)

v=Q('0.6919')
q,U,A=source('0.919375732309258 -0.015735108635972 0.030348571630339 -0.051810545495471',v)
x=vec('0.354477400344976 0.375928242325028 0.068747150567663 0.505793857028606 0.635222920174138 0 -0.10592171784223 -0.240296825036924')
y=vec('0.02453651723596 0.051014976437603 -0.675237071939071 0.022467261019744 0.720954782051548 0 0.003245236765187 0.143384870323768')
P=line(x)
Q0=pt(line(y))
w,z=prod(P,A),prod(Q0,A)
require(w>0 and z<0)
lam=-z/(w-z)
D=(lam*P+(1-lam)*Q0).expand()
D0=D-J/4
k=Q('0.00042974412')
R=(rho-k*D0-q*A).expand()
require(prod(D,A)==0 and D0.trace()==0)
require(Q('0.8')<q<Q('0.9') and n2(A)<Q('0.8')**2)
require(n2(P-Q0)<9*(w-z)**2)
pd(R-Q('0.02')*(J-P))
pd(pt(R)-Q('0.02')*(J-pt(Q0)))
rlo=Q('0.000315854643')
rhi=Q('0.000315854646')
require(rlo**2<k*k*n2(D0)<Q('0.00032')**2 and k<Q('0.0005'))
require(1/(2*k)*(Q('0.02')-Q('3.4')*Q('0.00064'))>Q('3.4')**2)
B=D+J/10**13
support(B,v,U)
pd(rho-J/100)
require(prod(B,rho)>0 and prod(B,rho)**2<rhi**2*n2(D0))
print('Frobenius inradius strictly between',rlo,rhi)
print('Exact primal and separating inequalities passed')
