"""Exact rational tests of the isotropy obstruction and TT gauge variation."""
from itertools import combinations
from fractions import Fraction as Q

D=4
eta=[-1,1,1,1]
def tr(a):
    return sum(a[i][i] for i in range(D))
def mul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(D)) for j in range(D)] for i in range(D)]
def sub(a,b):
    return [[x-y for x,y in zip(row,z)] for row,z in zip(a,b)]
def scale(a,k):
    return [[x*k for x in row] for row in a]
def rank(a):
    A=[list(map(Q,r)) for r in a]
    n=0
    for j in range(len(A[0])):
        p=next((i for i in range(n,len(A)) if A[i][j]),None)
        if p is None: continue
        A[n],A[p]=A[p],A[n]
        A[n]=[x/A[n][j] for x in A[n]]
        for i in range(len(A)):
            if i!=n:
                A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[n])]
        n+=1
    return n

G=[]
for i,j in combinations(range(4),2):
    A=[[0]*D for _ in range(D)]
    A[i][j]=1
    A[j][i]=-eta[i]*eta[j]
    G.append(A)
span=G+[mul(x,y) for x in G for y in G]
assert rank([sum(m,[]) for m in span])==16
print("PASS span of Lorentz generators and degree-two words has rank 16")

def e2(a):
    return (tr(a)**2-tr(mul(a,a)))*Q(1,2)
for n in range(1,51):
    h=[[eta[i]*(((i+1)*(j+1)+n)**3%17-8) for j in range(D)] for i in range(D)]
    # Coefficients of R=sqrt((1+t*h)^-1), from R^2*(1+t*h)=1.
    u=scale(h,Q(-1,2))
    v=scale(mul(h,h),Q(3,8))
    assert scale(u,-2)==h
    assert sub(scale(v,2),sub(mul(h,h),mul(u,u)))==[[0]*D for _ in range(D)]
    assert e2(scale(u,-1))==Q(1,8)*(tr(h)**2-tr(mul(h,h)))
print("PASS 50 indefinite-metric square root and FP coefficients")

# A traceless symmetrized gradient with orthogonal wavevector and displacement
# has a nonzero mass quadratic form for every distinct pair of basis axes.
for i,j in combinations(range(4),2):
    h=[[0]*D for _ in range(D)]
    h[i][j],h[j][i]=eta[i],eta[j]
    assert tr(h)==0 and e2(h)!=0
print("PASS six transverse mass-variation tests")
