def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
def signature(A):
    # Exact rational congruence. Use an off-diagonal pivot pair when necessary.
    n=len(A)
    out=0
    while A:
        n=len(A)
        i=next((i for i in range(n) if A[i][i]),None)
        if i is None:
            i,j=next((i,j) for i in range(n) for j in range(i) if A[i][j])
            # All diagonal entries vanish, 2 by 2 pivot has inertia (1,1).
            u=[k for k in range(n) if k not in (i,j)]
            z=A[i][j]
            A=[[A[k][l]-(A[k][i]*A[j][l]+A[k][j]*A[i][l])/z for l in u] for k in u]
        else:
            u=[k for k in range(n) if k!=i]
            z=A[i][i]
            out+=1 if z>0 else -1
            A=[[A[k][l]-A[k][i]*A[i][l]/z for l in u] for k in u]
    return out
def grid(N,s,t,u):
    g=[(F(m,2),i) for m in range(-2*N+s,2*N+1-s,2) for i in range(2)]
    R=[[F(int(i==j)*(t*int(m+n==0)+u*int(m+n==2*i-1))) for n,j in g] for m,i in g]
    B=[[m*F(int(i!=j and m+n==0),4) for n,j in g] for m,i in g]
    A=[r+[-b for b in v] for r,v in zip(R,B)]+[v+r for r,v in zip(R,B)]
    check(A==list(map(list,zip(*A))))
    return signature(A)//2
for t,u in [(1,0),(0,1),(0,-1),(2,1),(1,2),(-2,1)]:
    a=1 if t+u<0 else -1
    b=1 if t-u<0 else -1
    pair=tuple(grid(4,s,t,u) for s in [0,1])
    check(pair==(-a-b,-a+b))
    print("hoppings",t,u,"signature pair",pair)
