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
print("PASS")
