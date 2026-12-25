def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product,combinations
def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def adj(a):
    return [[x.conjugate() for x in col] for col in zip(*a)]
def sub(a,b):
    return [[x-y for x,y in zip(row,other)] for row,other in zip(a,b)]
for q in range(3,10):
    w=[1,1j,-1]+[1]*(q-3)
    W=[[w[i]*int(i==j) for j in range(q)] for i in range(q)]
    V=[[int(i==(j+1)%q) for j in range(q)] for i in range(q)]
    X=mul(V,V)
    R=mul(adj(W),V)
    Y=mul(W,mul(R,R))
    for B,A in [(V,X),(R,mul(adj(W),Y))]:
        check(mul(A,adj(B))==mul(adj(B),A))
    Z=sub(mul(X,adj(Y)),mul(adj(Y),X))
    check(all(Z[i][j]==(w[i-1]-w[(i+1)%q])*int(i==j) for i,j in product(range(q),repeat=2)))
    check(sum(w[i]**2*Z[i][i] for i in range(q))!=0)
paths=list(product(range(3),repeat=2))
paths=[x for x in paths if x[0]!=x[1]]
best=0
for b in product(range(2),repeat=6):
    D={e for e,t in zip(paths,b) if t}
    if not any(i!=k and j==l for (i,j),(l,k) in product(D,repeat=2)):
        best=max(best,len(D))
check(best==2)
for p in [2,3,5,7]:
    E={(a,b):{(x,(a*x+b)%p) for x in range(p)} for a,b in product(range(p),repeat=2)}
    check(sum(map(len,E.values()))==p**3)
    check(all(len(x&y)<=1 for x,y in combinations(E.values(),2)))
print("commutators q=3..9, all oriented triangle supports and four incidence graphs")
