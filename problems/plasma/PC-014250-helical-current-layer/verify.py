import sympy as sp
import math
s,n,q=sp.symbols('s n q',real=True)
U,H=sp.symbols('U H',positive=True)
p=sp.Function('p')(s,n)
f=sp.Function('F')(p)
K=sp.Matrix([-q*n,q*s,1])
h=sp.expand(K.dot(K))
ds=lambda u:sp.diff(u,s)
dn=lambda u:sp.diff(u,n)
dz=lambda u:q*(n*ds(u)-s*dn(u))
grad=sp.Matrix([ds(p),dn(p),dz(p)])
X,Y,Z=B=(f*K+grad.cross(K))/h
curl=sp.Matrix([dn(Z)-dz(Y)-q*X,dz(X)-q*Y-ds(Z),ds(Y)-dn(X)])
lap=ds(grad[0]/h)+dn(grad[1]/h)+dz(grad[2]/h)
assert sp.simplify(ds(X)+dn(Y)+dz(Z))==0
assert sp.simplify(B.dot(grad))==0
assert sp.simplify(B.dot(K)-f)==0
res=curl-sp.diff(f,p)*B-K*(2*q*f/h**2-lap-f*sp.diff(f,p)/h)
assert all(sp.factor(a)==0 for a in res)
print('div B, flux tangency, guide projection and all curl residuals verified')
tangent=sp.Matrix([1,0,0])+q*n*K/h
assert sp.factor(B.dot(tangent)-((1+q*q*s*s)*dn(p)-q*q*s*n*ds(p))/h)==0
print('reversing component identity verified')
m,b=sp.symbols('m b',real=True)
phi=b+sp.log(sp.cosh(m*sp.exp(-b)/sp.sqrt(H)))
assert sp.simplify(H*sp.diff(phi,m,2)-sp.exp(-2*phi))==0
print('leading inner profile equation verified')
# Dimensionless length a=1, edge guide strength G=1.
for S in [.025,.05,.1,.2]:
    amp=S/math.tanh(3.)
    V=amp**2
    T=(V/2+math.sqrt((V/2)**2+4*(1+S**2-V)))/2
    pitch=math.sqrt(T*T-1.)
    start=math.sqrt(1+S*S)
    bedge=-.5*math.log(T/2)
    Fs=lambda phi: math.sqrt(start**2-V*(1-math.exp(-2*phi)))
    print('S/G, qa, b, pitch period in a, planar estimate in a, ratio',
          S,pitch,bedge,2*math.pi/pitch,4/S,(2*math.pi/pitch)/(4/S))
    assert abs(Fs(bedge)/T-1)<1e-12
    assert abs(Fs(math.log(math.cosh(3)))-1)<1.e-12
    assert abs(amp*math.tanh(3.)-S)<1e-12
    assert abs(math.exp(-2*bedge)/T-.5)<1.e-12
    assert 1<T<2 and 2*T-V/2>0
    assert Fs(6.)>0 and pitch>0
print('all zero-thickness normalization checks passed')
