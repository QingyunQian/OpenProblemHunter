"""PC-10914. Exact kernel and determinant checks. SPDX-License-Identifier: Apache-2.0"""
import sympy as s

q, A, B, z = s.symbols("q A B z", positive=True)
D = lambda f: s.diff(f,z)
K = lambda q: (1+q*z)*s.exp(-q*z)
L = lambda f: D(D(f))-2*D(f)/z-q*q*f
assert s.simplify(L(K(q)))==0
assert s.simplify((K(q)*D(K(-q))-D(K(q))*K(-q))/z**2+2*q**3)==0

def poly(a):
    return 1+A*z if a==1 else z**a

# The coefficient of 1 determines the entire (1+Az) basis vector.
cols = []
for j in range(1,10):
    f = s.expand(s.cancel(s.exp(A*z)*L(poly(j)*s.exp(-A*z))))
    assert s.simplify(D(f).subs(z,0)-A*f.subs(z,0))==0
    cols.append([f.coeff(z,i) for i in [0]+list(range(2,10))])
T = s.Matrix(cols).T
assert T.is_upper and s.factor(T.det()-(A*A-q*q)**9)==0
print("TT radial matrix through degree 9 and both homogeneous modes verified.")
# Dirichlet particular solution for a two-mode source, at nonresonant data.
rhs = s.Matrix([1,2,3,5,7,11,13,17,19])
test = T.subs({A:5,q:3}).inv()*rhs
part = sum(test[i]*poly(i+1) for i in range(9))*s.exp(-A*z)
sol = (part-test[0]*K(q)).subs({A:5,q:3})
source = sum(rhs[i]*poly(i+1) for i in range(9))*s.exp(-A*z)
assert sol.subs(z,0)==0 and s.simplify(L(sol).subs(q,3)-source.subs(A,5))==0
assert s.det(s.Matrix([[12,-4*s.I*q],[4*s.I*q,0]]))==-16*q*q
print("Gravity Dirichlet inversion and scalar lapse-shift determinant verified.")
# YM radial factor for an exchange between two spatial cubic vertices.
exchange = (1/(B+q)-1/(A+B))/(A*A-q*q)
assert s.factor(exchange-1/((A+B)*(B+q)*(A+q)))==0
print("Four-gluon exchange denominator verified.")
# Cosmological three-point radial factor for three regular tensor modes.
a,b,c = s.symbols("a b c", positive=True)
E = a+b+c
P = s.expand((1+a*z)*(1+b*z)*(1+c*z))
assert P.coeff(z,1)==E
assert s.simplify(-E+P.coeff(z,2)/E+P.coeff(z,3)/E**2 -
                  (-E+(a*b+b*c+c*a)/E+a*b*c/E**2))==0
print("Three-graviton spatial-curvature radial factor verified.")

# Forest cofactor in a commutative one-component model with independent
# symmetric cubic/quartic/quintic vertices and inverse quadratic form G.
v3,v4,v5,G = s.symbols("v3 v4 v5 G")
V = {2:v3,3:v4,4:v5}
def partitions(S):
    """Unordered partitions via restricted growth strings, small n only."""
    from itertools import product
    for a in product(range(len(S)),repeat=len(S)):
        if a[0] or any(a[i]>max(a[:i])+1 for i in range(1,len(S))):
            continue
        yield tuple(tuple(j for i,j in enumerate(S) if a[i]==l) for l in range(1+max(a)))

def cofactor(n):
    states = [None]+sorted((p for p in partitions(tuple(range(n-1))) if len(p)>=2),key=len)
    M = s.eye(len(states))
    for j,p in enumerate(states[1:],1):
        M[0,j]=-V[len(p)]
    for i,p in enumerate(states[1:-1],1):
        first = next(j for j,x in enumerate(p) if len(x)>1)
        for split in partitions(p[first]):
            if len(split)<2:
                continue
            nxt = tuple(sorted(p[:first]+split+p[first+1:]))
            M[i,states.index(nxt)] += G*V[len(split)]
    return s.expand(M.cofactor(len(states)-1,0))

for n,expected in [(3,v3),(4,v4-3*G*v3**2),(5,v5-10*G*v3*v4+15*G**2*v3**3)]:
    val=cofactor(n)
    assert val==expected
    print("n =",n,"independent-vertex check =",val)

x = s.symbols("x")
weight = x + 6*x*x/(1-2*x) - x*x/(1-x)
assert weight.subs(x,s.Rational(1,4))==s.Rational(11,12)
assert weight.subs(x,s.Rational(51,200))<1
print("Planar block weight at 1/4 = 11/12, at 51/200 still < 1.")
