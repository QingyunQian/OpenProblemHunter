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
