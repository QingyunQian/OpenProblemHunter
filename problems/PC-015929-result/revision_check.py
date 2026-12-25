from fractions import Fraction as F
# A measure-and-prepare channel with Bloch curve (4t/5,3/5,0).
# Its shifted slice forces multiplier one. Orthogonal projection alone fails.
p=F(3,5)
def need(x):
    if not x: raise ArithmeticError
need(1+p*p>1)
for i in range(21):
    lam=F(i,20)
    # At u=2 all multipliers below one fail.
    need((4+p*p <= 4*lam+1-lam*(1-p*p))==(lam==1))
# Check the weighted Cauchy identity, including both limiting slopes.
for i in range(21):
    a=F(i,20)
    for pp in (F(0),p,F(1)):
        for j in range(-20,21):
            v=F(j,20)
            for z in (F(0),F(1,3)):
                diff=(1-a+a*pp**2)*(1-a+a*(v*v+z*z))-(1-a+a*pp*v)**2
                need(diff==a*(1-a)*(pp-v)**2+a*(1-a+a*pp**2)*z*z)
print("shifted slice and weighted residual, including both endpoint slopes, passed")
