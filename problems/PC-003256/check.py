from fractions import Fraction as F
def I(k):return F(1,2*k+1)-F(2,2*k+3)+F(1,2*k+5)
M=[[I(i+j+1) for i in range(3)]+[-I(j+4)] for j in range(3)]
for i in range(3):
    M[i]=[x/M[i][i] for x in M[i]]
    for j in range(3):
        if j!=i:M[j]=[a-M[j][i]*b for a,b in zip(M[j],M[i])]
c=[row[-1] for row in M]+[1]
print("coefficients",c)
for j in range(3):assert sum(x*I(i+j+1) for i,x in enumerate(c))==0
for p in [1,2]:
    x=F(p,p+2)
    rate=sum((i+1)*v*x**i for i,v in enumerate(c))/(p/x**2+2/(1-x)**2)
    assert rate
    print(p,rate)
