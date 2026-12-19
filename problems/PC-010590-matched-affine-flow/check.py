from fractions import Fraction as F
for D in (F(1),F(2),F(3)):
    f=F(1)
    total=F(0)
    acc=F(0)
    for _ in range(12):
        total+=f/2
        acc+=f/2+f/2*(1-D)
        f=f*D/2
    if acc!=1-f:raise ArithmeticError
    if D==2 and total!=6:raise ArithmeticError
    print("D, length, matched average",D,total,acc/total)

# H=1. Check null slicing normal, future frequency and slowness at both endpoints.
def dot(x,y): return -x[0]*y[0]+sum(a*b for a,b in zip(x[1:],y[1:]))
K=(1,1,0)
X=(0,0,1)
for r in (F(2),F(3),F(7,3)):
    u=((r+1/r)/2,(1/r-r)/2,0)
    N=tuple(a-b for a,b in zip(u,X))
    Y=tuple(a+(1-1/r)*b for a,b in zip(X,K))
    if dot(N,N)!=0 or dot(N,X)!=-1 or dot(N,K)!=-r or dot(N,Y)!=-r: raise ArithmeticError
    if dot(N,Y)/dot(N,K)!=1 or dot(N,X)/dot(N,K)!=1/r: raise ArithmeticError
print("expanding slicings verified")

prod=F(1)
for j in range(1,201):
    if prod!=F(1,j):raise ArithmeticError
    prod*=F(j,j+1)
# Two dependent Markov types. Average next transfer by row.
P=[[F(3,4),F(1,4)],[F(1,2),F(1,2)]]
U=[F(1,4),F(3,2)]
w=[F(1),F(0)]
b=max(sum(a*u for a,u in zip(row,U)) for row in P)
for j in range(50):
    if sum(w)>b**j or b>=1:raise ArithmeticError
    w=[U[t]*sum(w[q]*P[q][t] for q in range(2)) for t in range(2)]
print("conditional mean upper bound",b,"50-step expected product %.8g"%float(sum(w)))
