"""Exact symbolic checks of the gauge-notation reformulation of pure-gravity interactions and the Einstein-space propagator."""
from itertools import product, permutations
from sympy import Matrix, Rational as r, eye, zeros, trace, symbols, exp, diff, simplify

# Euclidean AdS4. Work with a cubic coefficient of the integrated
# three-dimensional slice. Factors of i from Fourier differentiation
# are suppressed in the tensors and restored by an overall minus sign.
I=range(3)
k=(Matrix([3,0,0]),Matrix([0,4,0]),Matrix([-3,-4,0]))
p=(Matrix.diag(0,1,-1),Matrix.diag(1,0,-1),
   Matrix([[16,-12,0],[-12,9,0],[0,0,-25]]))
assert sum(k,zeros(3,1))==zeros(3,1)
for v,P in zip(k,p):
    assert P*v==zeros(3,1) and trace(P)==0 and P==P.T
z=symbols("z",positive=True)
norm=[3,4,5]
for w in norm:
    h=(1+w*z)*exp(-w*z)
    assert simplify(diff(h,z,2)-2*diff(h,z)/z-w*w*h)==0
print("TT polarizations and radial equations passed")

# The product of two color-stripped derivative symbols
# X(u,v)_{ij} X(s,t)_{ab}, extended to arbitrary paired legs U,V.
def XX(U,V,i,j,a,b):
    return U[i,a]*V[j,b]-U[i,b]*V[j,a]-U[j,a]*V[i,b]+U[j,b]*V[i,a]
def W(x,i,a,b):
    return (k[x][b]*p[x][i,a]-k[x][a]*p[x][i,b])/2
def QQdW(U,V,x):
    return sum(XX(U,V,i,j,a,b)*k[x][i]*W(x,j,a,b)/2
               for i,j,a,b in product(I,repeat=4))
def QQWW(U,V,x,y):
    return -sum(XX(U,V,i,j,a,b)*W(x,i,a,c)*W(y,j,b,c)/2
                for i,j,a,b,c in product(I,repeat=5))
A=B=0
for x,y,t in permutations(I):
    # Q=exp(-gamma/2). W to first order suffices by stationarity.
    A+=QQdW(p[x]*p[y]/8,eye(3),t)+QQdW(eye(3),p[x]*p[y]/8,t)
    A+=QQdW(-p[x]/2,-p[y]/2,t)
    B+=QQWW(-p[x]/2,eye(3),y,t)+QQWW(eye(3),-p[x]/2,y,t)
print("paired three- and four-gluon contributions", -A,-B)

# Independent metric computation. det(exp(gamma))=1, so the trace
# connection vanishes. Only g^ij Gamma^k_il Gamma^l_jk remains.
def conn(P,w):
    return [Matrix(3,3,lambda a,b:(w[i]*P[a,b]+w[b]*P[i,a]-w[a]*P[i,b])/2)
            for i in I]
J=[conn(P,w) for P,w in zip(p,k)]
C=0
for x,y,t in permutations(I):
    H=conn(p[x]*p[y]/2,k[x]+k[y])
    for i in I:
        C+=2*trace((H[i]-p[x]*J[y][i])*J[t][i])
        for j in I:
            C-=p[x][i,j]*trace(J[y][i]*J[t][j])
assert A+B==C and C!=0
print("common slice coefficient",-C)
total=sum(norm)
sigma2=3*4+4*5+3*5
sigma3=3*4*5
radial=-total+r(sigma2,total)+r(sigma3,total**2)
F=exp(-total*z)*(1/z+r(sigma2,total)+sigma3*(z/total+r(1,total**2)))
integrand=(1+3*z)*(1+4*z)*(1+5*z)*exp(-total*z)/z**2
assert simplify(diff(F,z)+integrand)==0
assert (F-1/z).limit(z,0)==radial
print("renormalized radial factor",radial)
print("finite AdS4 cubic coefficient, L^2 and overall coupling omitted",-C*radial)

# Curvature mixing with Weyl part. Product S^2 x S^2, equal unit radii.
# R_iam b = delta_im delta_ab - delta_ib delta_am within each factor.
J4=range(4)
def R(i,a,j,b):
    if len({t//2 for t in (i,a,j,b)})>1: return 0
    return int(i==j and a==b)-int(i==b and a==j)
assert all(sum(R(i,a,j,a) for a in J4)==int(i==j) for i,j in product(J4,repeat=2))
def ym(h):
    return Matrix(4,4,lambda i,j:-h[i,j]-2*sum(R(j,b,a,i)*h[a,b] for a,b in product(J4,repeat=2)))
def grav(h):
    return Matrix(4,4,lambda i,j:2*sum(R(i,a,j,b)*h[a,b] for a,b in product(J4,repeat=2)))
def P(h):
    return h-eye(4)*trace(h)/2
for i,j in product(J4,repeat=2):
    h=zeros(4)
    h[i,j]=1
    h=h+h.T
    assert ym(h)+h==grav(h)
    assert grav(P(h))==P(grav(h))
print("coset curvature shift and trace map on a non-space-form Einstein product passed")

# Symbolic check of the gravity-supplied volume factor rho(Q) = det(Q Qbar^{-1})^{2/(d-2)}
# for Q = det(1+H)^{1/4} (1+H)^{-1/2} Qbar in d = 3, 4, 5 (eigenbasis of 1+H).
for d in (3, 4, 5):
    eig = symbols(f"a1:{d+1}", positive=True)
    det_1pH = 1
    for a in eig:
        det_1pH *= a
    det_QQinv = 1
    for a in eig:
        det_QQinv *= det_1pH**r(1, 4) * a**r(-1, 2)
    rho_Q = simplify(det_QQinv**r(2, d - 2))
    assert simplify(rho_Q - det_1pH**r(1, 2)) == 0
print("determinant volume identity rho(Q) = sqrt(det(1+H)) verified for d = 3, 4, 5")
