"""Exact sanity checks for PC-91742(a). These finite tests are not used in the proof."""
import sympy as s

t, z, d, x = s.symbols('t z d x')
# Two poles. Root shunt t, intercept 2, residues 3 and 4.
F = 2+t+3*t/(t+1)+4*t/(t+2)
A = 9
Y = s.cancel(A**2/(3/(t+1)+8/(t+2))-A)
assert s.cancel(F-t-A*Y/(A+Y)) == 0
C = s.limit(Y/t, t, s.oo)
u = s.cancel(Y-C*t)
K = s.limit(u, t, s.oo)
V = s.cancel(K*u/(K-u))
E, G = V.coeff(t), V.subs(t,0)
assert min(C,K,E,G)>0 and s.cancel(V-E*t-G)==0
print('angular shunts',1,C,E,'springs',A,K,'end ground',G)
M = s.diag(t-x,C*t-d*d*x,E*t-d*d*x)
for k,i in [(A,0),(K,1)]:
    v=s.eye(3)[:,i]-s.eye(3)[:,i+1]
    M+=k*v*v.T
M[2,2]+=G
M0=M.subs(d,0)
assert s.cancel(M0.det()/M0[1:,1:].det()-F+x)==0
print('static Schur complement and dynamic zero-scale pencil OK')
# Coupling to an earlier root under congruence
v,w=s.symbols('v w')
for j in range(1,10):
    assert s.cancel(d**(2*j)*(v/d**j-w/d**(j-1))**2-(v-d*w)**2)==0
# Check the rational interpolation identity on sample rational data.
nodes=[s.Rational(1,2),s.Rational(2,3),s.Rational(5,3)]
B=s.prod((z-a)/(z+a) for a in nodes)
H=s.cancel(B*sum(a**2/(B.diff(z).subs(z,a)*(z-a)) for a in nodes))
assert all(H.subs(z,a)==a**2 for a in nodes)
assert s.limit(H,z,s.oo)==0
for b in nodes:
    assert s.cancel(-2*s.residue(b**2*H/(b**2-z**2), z,b)-b*H.subs(z,b))==0
print('rescaling, interpolation and contour signs OK')
for ell in range(1,31):
    for k in range(ell+1):
        assert sum(1 if m==0 else 2 for m in range(ell+1)
                   for j in range(ell+1) if j+m==k)==2*k+1
print('multiplicity bookkeeping OK')
