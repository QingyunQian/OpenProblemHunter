# SPDX-License-Identifier: Apache-2.0
import sympy as s
from itertools import product
I = s.eye(2)
M = s.Matrix
X = M(s.symbols('x:4'))
Y = M([[0,0,0,1]])
def plane(T):
    return I.col_join(T)
def proj(P,Q):
    return plane(P)*(P-Q).inv()*(-Q).row_join(I)
def quartic(pairs):
    return s.expand(M.hstack(X,*[proj(P,Q)*X for P,Q in pairs]).det(method='berkowitz'))
# flag and external residues
h,k,l,A,B,x = s.symbols('h k l A B x')
K=M([[0,k],[l,h]])
D=M([1,A])*M([[1,B]])
v=plane(K)*M([-B,1])
y=M([[-A,1]])*(-K).row_join(I)
assert (y*v)[0].expand()==0
assert M([v[0],v[2],v[3],y[0],y[2]]).jacobian([k,l,h,A,B]).det() in (1,-1)
P=M(2,2,s.symbols('p:4'))
Q=M(2,2,s.symbols('q:4'))
e=lambda T: (K+x*D-T).det().expand()
p,q=e(P),e(Q)
assert s.expand((y*plane(P)*(P-Q).adjugate()*(-Q).row_join(I)*v)[0] + (p.coeff(x)*q.subs(x,0)-q.coeff(x)*p.subs(x,0)))==0
print('PASS external resultant, flag Jacobian')
a,b,c,d= s.symbols('a b c d')
u=s.symbols('u')
col=M([a,b])*M([[1,B]])-M([c,d])*M([[1,u]])
assert s.expand(col.det()+(a*d-b*c)*(u-B))==0
print('PASS collinearity factorization')
J=s.ones(2)
C=s.kronecker_product(s.ones(3)-s.eye(3),J)
H=M.diag(s.Matrix([[4]]),-2*s.eye(6),-2*s.eye(6))
H[0,1:]=s.ones(1,12)
H[1:,0]=s.ones(12,1)
H[1:7,7:]=C
H[7:,1:7]=C
assert H.rank()==11
print('PASS line and hyperplane rank 11')
def pivots(cols,p):
    dic={}
    ids=[]
    for j,c in enumerate(cols):
        v={k:a%p for k,a in c.items() if a%p}
        while v:
            m=min(v)
            if m not in dic:
                dic[m]={k:a*pow(int(v[m]),-1,p)%p for k,a in v.items()}
                ids.append(j)
                break
            s=v[m]
            for k,a in dic[m].items():
                y=(v.get(k,0)-s*a)%p
                if y: v[k]=y
                else: v.pop(k,None)
    return ids
ps=list(product(range(4),repeat=3))
keys=[a for a in product(range(1,4),repeat=3) if sum(a)%4]
mats=[{a:pow(10,sum(u*v for u,v in zip(a,r)),101) for a in keys} for r in ps]
pivs=pivots(mats,101)
assert len(keys)==len(pivs)==21
print('PASS Pham pivots (lexicographic, zero based)',pivs)
ext=[s.zeros(2),I,M([[2,3],[-5,7]]),M([[7,2],[4,-3]]),M([[9,4],[3,2]]),M([[3,5],[6,-2]])]
pairs=list(zip(ext[::2],ext[1::2]))
for j,U in enumerate(ext):
    for V in ext[:j]:
        assert (U-V).det()%101
F=quartic(pairs)
coef,poly=s.Poly(F,*X).clear_denoms(convert=True)
assert coef%101
def mon(d,n=4):
    if n==1:
        yield (d,)
    else:
        for i in range(d+1):
            for v in mon(d-i,n-1):
                yield (i,)+v
def cols():
    for t in X:
        G=poly.diff(t).as_dict()
        for a in mon(6):
            yield {tuple(i+j for i,j in zip(b,a)):int(c) for b,c in G.items()}
rank=len(pivots(cols(),101))
print('degree-9 Jacobian-column rank',rank)
assert rank==220
print('PASS smooth wheel quartic over Q')

# Gamma expansion. Map a -> rational Gaussian prefactor of
# prod_j<3 Gamma((a_j+1)/4) / Gamma(1-(a_3+1)/4)
def coefficients(F,r,k):
    G = sum(x**4 for x in X[:3])-X[3]**4
    U=s.Poly(F-G,*X)**k
    out={}
    for a,c in U.terms():
        if any(t%4==3 for t in a): continue
        z=(-1)**k*c/(64*s.factorial(k))
        for j in range(3):
            z*=s.I**(r[j]*(a[j]+1))*(1-s.I**(a[j]+1))
        out[a]=s.expand(z)
    return out
assert coefficients(F,ps[0],0)=={(0,0,0,0):(-1-s.I)/32}
for k in (1,2):
    terms=coefficients(F,ps[0],k)
    a=min(terms)
    print('order',k,'monomials',len(terms),'first term',a,terms[a])

# A separate, well scaled sample in the canonical cross-ratio chart.
def lift(R,root=1,parity=1):
    d={j:R[1,j] for j in range(3,6)}
    tr={j:1+d[j]-R[2,j] for j in d}
    def L(i,j):
        return R[i,j]-d[i]-d[j]+tr[i]*tr[j]
    a=(tr[3]+root*s.sqrt(tr[3]**2-4*d[3]))/2
    b=tr[3]-a
    c=(L(3,4)-b*tr[4])/(a-b)
    h=(L(3,5)-b*tr[5])/(a-b)
    u=tr[4]-c
    v=tr[5]-h
    t=c*u-d[4]
    r=L(4,5)-c*h-u*v
    x=(r+parity*s.sqrt(r**2-4*t*(h*v-d[5])))/(2*t)
    return [s.diag(a,b),M([[c,1],[t,u]]),M([[h,x],[r-t*x,v]])]
target=[s.zeros(2),s.eye(2),s.diag(-1,-s.Rational(3,2)),M([[3,2],[-3,-1]])/2,M([[3,-4],[3,-1]])/2]
def ratios(P):return {(i+1,j+1):(p-q).det() for i,p in enumerate(P) for j,q in enumerate(P) if i<j}
R=ratios(target)
print('wheel sample R',R)
assert all(R.values())
for sign in (1,-1):
    Q=lift(R,1,sign)
    assert ratios(target[:2]+Q)==R
    if Q==target[2:]:
        print('sample square root signs',1,sign)
        found=True
assert found
E=[s.diag(0,0,1,1),proj(I,target[2]),proj(*target[3:])]
Fw=s.expand(M.hstack(X,*[V*X for V in E]).det(method='berkowitz'))
poly=s.Poly(4*Fw,*X).clear_denoms(convert=True)[1]
assert len(pivots(cols(),101))==220
print('new wheel sample smooth')
