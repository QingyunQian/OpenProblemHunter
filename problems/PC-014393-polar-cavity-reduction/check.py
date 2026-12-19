from fractions import Fraction as F
# In mass coordinates choose bare frequency squared 1.
def det(x):
    return (3-x)*(2-x)*(5-x)-(5-x)-(2-x)


for a,b in ((0,2),(2,5),(5,8)):
    if det(a)*det(b)>=0:
        raise ArithmeticError
    a,b=F(a),F(b)
    for _ in range(20):
        m=(a+b)/2
        if det(m)*det(a)>0:
            a=m
        else:
            b=m
    print("squared frequency bracket",a,b)
if det(0)!=23 or F(1,2)+F(4,5)+F(1,2)+F(1,5)!=2:
    raise ArithmeticError
print("static screened inverse stiffness",F(10,23))

# Exact 4x4 vs Schur-reduced 3x3 electronic-background model (Omega_e^2 = 100, eta = 2)
def mat_inv(M):
    n=len(M)
    A=[[F(M[i][j]) for j in range(n)]+[F(1 if i==j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv=next(r for r in range(col,n) if A[r][col]!=0)
        A[col],A[piv]=A[piv],A[col]
        d=A[col][col]
        A[col]=[x/d for x in A[col]]
        for r in range(n):
            if r!=col and A[r][col]!=0:
                f=A[r][col]
                A[r]=[A[r][c]-f*A[col][c] for c in range(2*n)]
    return [row[n:] for row in A]

Om2,eta=F(100),F(2)
Kyy=Om2+2*eta*eta # 108
Kry=[2*eta,-eta,-eta] # [4, -2, -2]
Kfull=[
    [F(3),2*eta,F(-1),F(-1)],
    [2*eta,Kyy,-eta,-eta],
    [F(-1),-eta,F(2),F(0)],
    [F(-1),-eta,F(0),F(5)],
]
Krr=[[F(3),F(-1),F(-1)],[F(-1),F(2),F(0)],[F(-1),F(0),F(5)]]
Keff=[[Krr[i][j]-Kry[i]*Kry[j]/Kyy for j in range(3)] for i in range(3)]
inv_full=mat_inv(Kfull)
inv_eff=mat_inv(Keff)
keep=[0,2,3]
for i in range(3):
    for j in range(3):
        if inv_full[keep[i]][keep[j]]!=inv_eff[i][j]:
            raise ArithmeticError("static Schur mismatch")
if inv_eff[0][0]!=F(263,588):
    raise ArithmeticError("unexpected chi_XX(0)")
for s in (F(0),F(1),F(3),F(6)):
    Ks_full=[[Kfull[i][j]-(s if i==j else F(0)) for j in range(4)] for i in range(4)]
    Gs_full_inv=mat_inv(Ks_full)
    # Exact dynamic Schur Hessian vs static Keff - s I
    Kyy_s=Kyy-s
    Keff_exact=[[Krr[i][j]-(s if i==j else F(0))-Kry[i]*Kry[j]/Kyy_s for j in range(3)] for i in range(3)]
    Keff_static_s=[[Keff[i][j]-(s if i==j else F(0)) for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            if mat_inv(Keff_exact)[i][j]!=Gs_full_inv[keep[i]][keep[j]]:
                raise ArithmeticError("dynamic Schur mismatch")
            diff_op=Keff_static_s[i][j]-Keff_exact[i][j]
            if diff_op!=s*Kry[i]*Kry[j]/(Kyy*Kyy_s):
                raise ArithmeticError("resolvent diff mismatch")
bound_S6=6*eta*eta*6/(Kyy*(Kyy-6))
if bound_S6!=F(2,153):
    raise ArithmeticError("bound mismatch")
print("electronic-background static match",inv_eff[0][0],"effective inverse-operator diff bound on |s|<=6:",bound_S6)

# Weyl pole-position check: compare low-energy eigenvalues of Kfull vs Keff in [0, 6]
def mat_det(M):
    n=len(M)
    A=[[F(M[i][j]) for j in range(n)] for i in range(n)]
    det_val=F(1)
    for col in range(n):
        piv=next((r for r in range(col,n) if A[r][col]!=0),None)
        if piv is None:
            return F(0)
        if piv!=col:
            A[col],A[piv]=A[piv],A[col]
            det_val=-det_val
        d=A[col][col]
        det_val*=d
        for r in range(col+1,n):
            if A[r][col]!=0:
                f=A[r][col]/d
                for c in range(col,n):
                    A[r][c]-=f*A[col][c]
    return det_val

def bisect_root(fn,lo,hi,iters=40):
    a,b=F(lo),F(hi)
    fa=fn(a)
    assert fa*fn(b)<0, (a,b,fa,fn(b))
    for _ in range(iters):
        m=(a+b)/2
        fm=fn(m)
        if fa*fm>0:
            a,fa=m,fm
        else:
            b=m
    return (a+b)/2

def char_val(M,s):
    n=len(M)
    return mat_det([[M[i][j]-(s if i==j else F(0)) for j in range(n)] for i in range(n)])

for idx,(lo,hi) in enumerate(((F(0),F(2)),(F(2),F(5)))):
    s_full=bisect_root(lambda s: char_val(Kfull,s),lo,hi)
    s_eff=bisect_root(lambda s: char_val(Keff,s),lo,hi)
    shift=abs(s_full-s_eff)
    assert shift<=bound_S6, (shift,bound_S6)
    print(f"Weyl pole {idx}: full={float(s_full):.6f} eff={float(s_eff):.6f} |shift|={float(shift):.6f} <= {float(bound_S6):.6f}")
