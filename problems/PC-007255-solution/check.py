"""Exact finite checks of the curvature cutoff and Jacobi-field constraints."""
import sympy as s
from itertools import permutations

t=s.Symbol('t',real=True)
u=s.Function('u')(t)
# On 0<t<1 the cutoff is exp(-1/(1-t))/(exp(-1/t)+exp(-1/(1-t))).
a,b=s.symbols('a b',positive=True)
chi=b/(a+b)
chip=s.factor(s.diff(chi,a)*a/t**2-s.diff(chi,b)*b/(1-t)**2)
assert s.simplify(chip+a*b*(t**-2+(1-t)**-2)/(a+b)**2)==0
# Warped collar f' = -exp(-t) chi(t)
assert s.simplify(s.diff(-s.exp(-t)*u,t)-s.exp(-t)*(u-s.diff(u,t)))==0
print('cutoff derivative and convexity identity checked')

# Seam coordinates (normal, boundary tangent, circle 1,...,circle m).
# The incoming and outgoing parallel-field values must coincide after gluing.
c,d,r,h=s.symbols('c d r h')
for m in [1,2,3,4,5]:
    w=s.symbols('w1:'+str(m+1))
    p=s.symbols('p1:'+str(m+1))
    q=s.symbols('q1:'+str(m+1))
    vel=s.Matrix((r,h)+p)
    E=s.eye(m+2)[:,2:]
    W=s.Matrix(w)
    Q=s.Matrix(q)
    for j in range(m):
        M=s.eye(m+2)
        M[0,0]=-1
        M.row_swap(1,2+j)
        assert M.T*M==s.eye(m+2)
        eq=M*(c*vel+E*W)-(d*M*vel+E*Q)
        assert s.expand(eq[0]-(d-c)*r)==0
        eq=eq.subs(d,c)
        assert eq[1]==w[j]
        assert eq[2+j]==-q[j]
        for i in range(m):
            if i!=j:assert eq[2+i]==w[i]-q[i]
    for order in permutations(range(m)):
        mat=s.eye(m)[list(order),:]
        assert abs(mat.det())==1
    print('dimension',m+2,'all swap and order checks passed')
