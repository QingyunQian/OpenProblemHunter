def check(value):
    if not value: raise ArithmeticError("test failed")

# Check path cofactor and the sector secular equation by independent dense elimination.
from math import prod
def det(M):
    a=[r[:] for r in M];p=1
    for i in range(len(a)):
        p*=a[i][i]
        for j in range(i+1,len(a)):
            z=a[j][i]/a[i][i]
            for k in range(i+1,len(a)):a[j][k]-=z*a[i][k]
    return p
for L in range(5,14):
    for mode in [0,1]:
        ds=lambda k:min(k%L,(-k)%L)
        B=.1*sum(ds(j)**(-.5) for j in range(1,L))
        b=[B if mode else (.1*ds(j-1)**(-.5) if j!=1 else 0) for j in range(L)]
        E=-7
        for w in [-1,1]:
            M=[[0.]*(L+1) for _ in range(L+1)]
            for i in range(L):
                M[i][i]=5+b[i]-E
                j=(i+1)%L
                M[i][j]=M[j][i]=-.5*(w if not j else 1)
            M[L][L]=-6+b[0]-E;M[0][L]=M[L][0]=b[0]
            D=[r[1:L] for r in M[1:L]]
            d=det(D)
            S=.25*(det([r[1:] for r in D[1:]])+det([r[:-1] for r in D[:-1]])+2*w*.5**(L-2))/d
            ratio=det(M)/d
            check(abs(ratio-((M[0][0]-S)*M[L][L]-b[0]**2))<1e-10)
print("36 dense flux-sector determinants match the endpoint cofactor formula")
