def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for s in (F(1,10),F(1,3),F(4,5),F(19,20)):
    nu=(1+s*s)/(2*(1-s*s))
    I=(1-s)/(2*(1+s))
    check(nu*nu-(nu-I)**2==F(1,4))
    check((1-s)**2*(nu-F(1,2))+s*s-s+2*s*I==0)
    for v in ([1],[1,0,3],[0,1,2,5,1],[3,1,4,1,5,9]):
        w=v+[0]
        d=sum(x*x for x in w)
        n=F(sum(j*x*x for j,x in enumerate(w)),d)
        skew=2*n+1-2*F(sum(j*w[j]*w[j-1] for j in range(1,len(w))),d)
        cost=(1-s)**2*n+s*s-s+s*skew
        check(cost==sum(j*(w[j]-s*w[j-1])**2 for j in range(1,len(w)))/d)
        aff2=(1-s*s)*sum(s**j*x for j,x in enumerate(w))**2/d
        check(1-aff2<=2*cost/(1-s*s))
print("four thermal identities and sixteen exact finite-support residuals passed")
