def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import permutations,product
from fractions import Fraction as F
C=[]
for p in permutations(range(3)):
    s=(-1)**sum(p[i]>p[j] for j in range(3) for i in range(j))
    for a,b in product([-1,1],repeat=2):
        C.append([F((a,b,s*a*b)[j]*int(i==p[j])) for i in range(3) for j in range(3)])
def rank(M):
    n=0
    for i in range(len(M[0])):
        q=next((j for j in range(n,len(M)) if M[j][i]),None)
        if q is None:continue
        M[n],M[q]=M[q],M[n]
        for j in range(n+1,len(M)):
            M[j]=[x*M[n][i]-y*M[j][i] for x,y in zip(M[j],M[n])]
        n+=1
    return n
face=[r for r in C if sum(r[2::3])==1]
check(len(face)==12 and len(C)==24)
for G,k in [(C,9),(face,8)]:
    check(rank([r+[F(1)] for r in G])==k+1)
    print(len(G),k,"affine dimension")
check([sum(col)/12 for col in zip(*face)]==[0,0,F(1,3)]*3)
for s in product([-1,1],repeat=3):
    if s[0]*s[1]*s[2]==1:check(s!=(-1,-1,-1))
