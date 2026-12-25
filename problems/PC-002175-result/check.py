def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import product
# An efficient, non-Gaussian two-bit experiment, whitened hbar=2.
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
base=list(product([-1,1],repeat=2))
def mean(f):return sum(f(x) for x in base)*Q(1,4)
for scale in [Q(1),Q(2),Q(1,3)]:
    for extra in [Q(0),Q(1,2)]:
        def y(x):return (scale*x[0],x[1]/scale)
        def score(x):return (x[0]/scale+extra*x[0]*x[1],scale*x[1])
        for i,j in product(range(2),repeat=2):
            check(mean(lambda x:y(x)[i]*score(x)[j])==int(i==j))
        for a,b in product(base+[(2,0)],repeat=2):
            d=sub(a,b)
            info=mean(lambda x:dot(d,score(x))**2)
            var=mean(lambda x:dot(d,y(x))**2)
            rate=(info+var)/8
            check(rate==Q(dot(d,d),4)+mean(lambda x:dot(d,sub(score(x),y(x)))**2)/8)
            # Complex cross term with the mean of the two first derivatives.
            check(mean(lambda x:dot(d,y(x))*dot(add(a,b),score(x)))/4==Q(dot(a,a)-dot(b,b),4))
        check((mean(lambda x:dot(sub(score(x),y(x)),sub(score(x),y(x))))==0)==(scale==1 and extra==0))
print('six discrete experiments, including score defects, passed')
# Dirichlet identity and record/noise constants for a grounded path.
for n in range(2,23):
    f=[0]+[i*i%7-3 for i in range(n)]+[0]
    rho=[2*f[i]-f[i-1]-f[i+1] for i in range(1,n+1)]
    g=[x-y for x,y in zip(f,f[1:])]
    check(dot(f[1:-1],rho)==dot(g,g))
print('grounded Dirichlet energies agree')

# Rational realization with noncommuting covariance and information.
# Write u=(a,b) with each a^2=0 or 2. Cross terms between odd and even
# scores vanish by sign symmetry. Work with E[uu^t] in rational coordinates
# via the equivalent standardized ternary law below (unit variance).
def mm(A,B):
    return tuple(tuple(dot(x,y) for y in zip(*B)) for x in A)
def mv(A,v):return tuple(dot(x,v) for x in A)
def tr(A):return tuple(zip(*A))
def plus(A,B):return tuple(add(x,y) for x,y in zip(A,B))
I=((1,0),(0,1))
L=((1,0),(Q(1,2),2))
Li=((1,0),(Q(-1,4),Q(1,2)))
R=((Q(1,2),1),(1,Q(-1,3)))
A=mm(L,tr(L))
B=plus(mm(tr(Li),Li),mm(R,tr(R)))
check(mm(A,B)!=mm(B,A))
# Exact ternary law with all zero, odd and even moments as in the proof.
# A custom quadratic extension stores a+b*sqrt(2) to evaluate each outcome.
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[1]*y[0]+x[0]*y[1]
def cross(a,b):
    z=[Q(0),Q(0)]
    for l,m in product([-1,0,1],repeat=2):
        u=(l,m)
        t=(2*l*l-1,2*m*m-1)
        X=tuple(zip((0,0),mv(L,u)))
        Y=tuple(zip(mv(R,t),mv(tr(Li),u)))
        pair=mul((X,Y)[a[0]][a[1]],(X,Y)[b[0]][b[1]])
        weight=Q(1, (4 if l else 2)*(4 if m else 2))
        z=add(z,tuple(q*weight for q in pair))
    check(z[1]==0)
    return z[0]
for x,y in product((0,1),repeat=2):
    G=tuple(tuple(cross((x,i),(y,j)) for j in range(2)) for i in range(2))
    check(G==((A,I),(I,B))[x][y])
for x in (Q(1),Q(9,8),Q(5,2),Q(10)):
    eps=(x+1/x-2)/2
    check((x-1-eps)**2==eps*(2+eps))
    check((1/x-1-eps)**2==eps*(2+eps))
print("nine-outcome coupled meter, all covariance blocks and sharp stability endpoints passed")
