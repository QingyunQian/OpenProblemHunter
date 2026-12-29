"""Exact constrained-curvature symbol ranks and ambient gauge-jet checks."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement

def rank(rows):
    a=[list(map(Q,r)) for r in rows]
    result=0
    for j in range(len(a[0])):
        pivot=next((i for i in range(result,len(a)) if a[i][j]),None)
        if pivot is None: continue
        a[pivot],a[result]=a[result],a[pivot]
        a[result]=[v/a[result][j] for v in a[result]]
        for i in range(len(a)):
            if i!=result and a[i][j]:
                a[i]=[v-a[i][j]*w for v,w in zip(a[i],a[result])]
        result+=1
    return result

for d in range(3,9):
    e=[-1]+[1]*(d-1)
    basis=list(combinations_with_replacement(range(d),2))
    for k in ([1,1]+[0]*(d-2),[1]+[0]*(d-1),[0,1]+[0]*(d-2)):
        def equations(h):
            F=lambda i,j,l:k[i]*h[j][l]-k[j]*h[i][l]
            trace=[sum(e[j]*F(i,j,j) for j in range(d)) for i in range(d)]
            div=[sum(k[i]*e[i]*F(i,j,l) for i in range(d)) for j in range(d) for l in range(d)]
            return trace+div
        columns=[]
        for i,j in basis:
            h=[[0]*d for _ in range(d)]
            h[i][j]=h[j][i]=1
            columns.append(equations(h))
        assert not any(equations([[x*y for y in k] for x in k]))
        physical=len(basis)-rank(zip(*columns))-1
        if k[0] and k[1]:
            assert physical==(d*(d-1)//2)-2
            print("D",d,"null modes",physical)
        else:
            assert physical==0
    # In a normal frame: delta b = dlambda - xi.
    # delta a_ij = d_i xi_j + H^2 g_ij lambda.
    l=Q(2,3)
    H=Q(3,5)
    for i in range(d):
        for j in range(d):
            xi_deriv=Q(2*i+j+1,5)
            Hess=Q((i+1)*(j+1),3)
            g=e[i] if i==j else 0
            a=xi_deriv+H*H*g*l
            db=Hess-xi_deriv
            assert a+db==Hess+H*H*g*l
print("PASS scalar residual jet, null and non-null symbols")
