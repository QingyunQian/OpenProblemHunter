"""Exact checks for PC-5100. Run with Python 3 and SymPy, assertions enabled."""
from sympy import *
a,b,q,y,k=symbols('c1 c2 q y k',positive=True)
def canon(M):
    return M.applyfunc(factor)
def check(name,M):
    z=canon(M)
    print(name,z,flush=True)
    assert z.is_zero_matrix
z=1-y
G=(a*y+b*z)**2
E=G/(4*y*z)
L=Matrix([[a**2*(3*a**2*y+q**2*z)*z,a*b*(3*a*b-q**2)*y*z],[a*b*(3*a*b-q**2)*y*z,b**2*(3*b**2*z+q**2*y)*y]])/(3*G)
tau=a**2*b**2*q**2*y*z/(3*G)
assert factor(L.det()-tau)==0
F=(k+1)**4
H=2*(k**2-1)*(k+2)**2
J=(k**2-3)*(k+1)*(k+3)
assert expand(H-F-J)==0
L4=Matrix([[a**3*(a*F*y+b*H*z)*z,-a**2*b**2*J*y*z],[-a**2*b**2*J*y*z,b**3*(b*F*z+a*H*y)*y]])/(F*G)
assert factor(L4.det()-a**3*b**3*H*y*z/(F*G))==0
print('Both determinant identities passed',flush=True)
# Factor out sqrt(3ab-q^2) in K and B.
s=3*a*b-q**2
K=2*Matrix([b/a,-a/b])/q
B=Matrix([a**2,b**2])/(2*G)
P=-q/G
I=canon(L.adjugate()/tau)
D=factor(E.diff(y)/(2*E))
U=canon(-L.diff(y)/(2*E))
T=canon(I*L.diff(y)/2)
assert factor(D+T.trace())==0
lower=canon(L*K)
raised=canon(I*B/E)
B2=factor(2*s*B.dot(raised))
Ryy=factor(D.diff(y)-D**2-(T*T).trace())
R=canon(U.diff(y)-U*T-T.T*U)
check('Ricci yy',Matrix([[Ryy+G.diff(y)**2/(2*G**2)-(G.diff(y,2)-D*G.diff(y))/G-E*B2-E*(2*P**2-B2)/3]]))
check('Ricci angular',R-s*lower*lower.T/(2*G**2)+U*G.diff(y)/G-2*s*B*B.T/E-L*(2*P**2-B2)/3)
assert factor(K.dot(B))==0
star=a*b*q/(2*sqrt(3))*Matrix([-raised[1],raised[0]])
check('Maxwell angular',L*(G*raised).diff(y)-lower*P-4/sqrt(3)*G*P*star)
alpha=factor(s*K.dot(lower)/(2*G)-(G.diff(y)/E).diff(y)/2+4*G*P**2/3+G*B2/3)
print('alpha',alpha)
assert alpha==4


# Evaluate M, dM/dx and N at the equator for one nonhomogeneous rotating example.
e={a:1,b:2,q:2,y:S.Half}
g=L.subs(e)
g1=L.diff(y).subs(e)/2
t=tau.subs(e)
t1=tau.diff(y).subs(e)/2
J=Matrix([[0,1],[-1,0]])
dB=(sqrt(s)*B/sqrt(3)).subs(e)
dM=(-P*a*b*q/6).subs(e)
dY=(sqrt(s)*lower*a*b*q/(4*sqrt(3)*G)).subs(e)
X=diag(g,1/t)
X1=g1.row_join(-dY/t).col_join((-dY.T/t).row_join(Matrix([[-t1/t**2]])))
B1=(-dM*g*J/t).row_join(-g*J*dB).col_join((-dB.T*J/t).row_join(zeros(1)))
U1=dB.col_join(Matrix([[-dM/t]]))
V1=(g.inv()*dB).col_join(Matrix([[-dM]]))
M0=diag(X,X.inv(),1)
M1=X1.row_join(B1).col_join(B1.T.row_join(-X.inv()*X1*X.inv()))
M1=M1.row_join(sqrt(2)*U1.col_join(V1))
M1=M1.col_join(M1[:,6].T.row_join(zeros(1)))
N0=canon(M0.inv()*M1/2)
print('N0=',N0,'trace square',factor((N0*N0).trace()))
print('N0^3-N0=',canon(N0**3-N0))

assert (N0**3-N0).applyfunc(factor).is_zero_matrix
assert factor((N0*N0).trace())==4 and factor(N0.trace())==0

# Direct linearized current and Einstein source in the normal frame.
r,x=symbols('r x',positive=True)
w=1-x**2
n=[1,0,-1,-1,0,1,0]
N=diag(*n)
assert (N*N).trace()==4
def direction(*terms):
    Y=zeros(7)
    for i,j,v in terms:
        Y[i-1,j-1]=Y[j-1,i-1]=v
    return Y
d=sqrt(2)
modes=[
 ('12',1,direction((1,2,1),(4,5,-1))),
 ('23',1,direction((2,3,1),(5,6,-1))),
 ('b1',1,direction((1,7,d),(4,7,d),(3,5,-1),(2,6,1))),
 ('mu',1,direction((3,7,-d),(6,7,-d),(1,5,-1),(2,4,1))),
 ('13',2,direction((1,3,1),(4,6,-1)))]
assert Matrix.hstack(*(Y.reshape(49,1) for _,_,Y in modes)).rank()==5
t=(1+x)/(1-x)
M=diag(*(t**i for i in n))
J=2*N/w
for name,m,Y in modes:
    assert N*N*Y-2*N*Y*N+Y*N*N==m*m*Y
    # Off-diagonal directions have zero stress cross terms.
    for j in [0,1,2,5]:
        g=m+j
        c=gegenbauer(j,m+S.Half,x)
        Z=zeros(7)
        for i in range(7):
            for k in range(7):
                if Y[i,k]:
                    u,h=m+n[i]+n[k],m-n[i]-n[k]
                    assert min(u,h)>=0 and u%2==h%2==0
                    Z[i,k]=Y[i,k]*(1+x)**(u//2)*(1-x)**(h//2)
        D=Z*c*r**g
        dx=canon(M.inv()*(D.diff(x)-D*J))
        dr=canon(M.inv()*D.diff(r))
        assert (J*dx).trace()==(J*dr).trace()==0
        assert canon((w*dx).diff(x)+(r**2*dr).diff(r)).is_zero_matrix
    print('tangent',name,'m',m,'j=0,1,2,5: regular polynomial, current and stress passed')
