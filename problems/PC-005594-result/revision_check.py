from fractions import Fraction as F
# Sparse matrix units, ordinary (real) products
def add(*terms):
    s={}
    for M in terms:
        for k,t in M.items():s[k]=s.get(k,0)+t
    return {k:t for k,t in s.items()if t}
def times(a,M):return {k:a*v for k,v in M.items()}
def T(M):return {(j,i):v for (i,j),v in M.items()}
def product(A,B):
    return add(*({(i,l):v*w} for (i,j),v in A.items() for (k,l),w in B.items() if j==k))
def derivative(H,P,r):
    out=[]
    for M in ({(1,0):1},{(4,1):1,(4,2):r}):
        D=add(product(M,H),times(-1,product(H,M)))
        for X,Y in [(D,M),(M,D)]:
            L=product(T(Y),X)
            out.extend([product(product(X,P),T(Y)),times(F(-1,2),add(product(P,L),product(L,P)))])
    return add(*out)
A={(2,1):1,(1,2):-1}
B={(3,0):1,(0,3):-1}
for t in [F(-1),F(0),F(2,3),F(1),F(2)]:
    P=times(1/(1+t*t),{(0,0):1,(3,3):t*t,(0,3):-t,(3,0):-t})
    for r in (F(-2),F(0),F(1),F(3,2)):
        u=derivative(A,derivative(B,P,r),r).get((4,4),0)
        v=derivative(B,derivative(A,P,r),r).get((4,4),0)
        if (u,v)!=(4*r*t/(1+t*t),0):raise ArithmeticError
        for sn,cs in [(0,1),(1,0),(F(4,5),F(3,5)),(0,-1)]:
            M=add(A,times(sn,B))
            N=times(cs,B)
            w=add(derivative(N,derivative(M,P,r),r),times(-1,derivative(M,derivative(N,P,r),r)))
            if F(w.get((4,4),0),2)!=-2*r*t*cs/(1+t*t):raise ArithmeticError
print("80 rational parameter triples, including zero and reversed orientations, passed")
