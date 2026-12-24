def check(value):
    if not value: raise ArithmeticError("test failed")

# Indices of 1,i,j,k,l,il,jl,kl. Verify the two local brackets.
def q(a,b):
    return (-1 if (a==b!=0 or (a,b) in [(2,1),(3,2),(1,3)]) else 1,a^b)
def octprod(a,b):
    x,y=a%4,b%4
    if a<4 and b<4: return q(x,y)
    if a<4:
        s,z=q(y,x)
        return s,z+4
    if b<4:
        s,z=q(x,y)
        return (-s if y else s),z+4
    s,z=q(y,x)
    return (s if y else -s),z
def A(a,b):
    return octprod(a,b) if b and a!=b else (0,0)
def B(a,b):
    return (1,a^b) if b in (0,a) else (0,0)
def comp(F,G,a,b,x):
    s,j=G(b,x)
    t,k=F(a,j)
    return [s*t*(p==k) for p in range(8)]
for a in range(1,8):
    for x in range(8):
        check(not any(comp(A,B,a,a,x)+comp(B,A,a,a,x)))
        for F,s in ((A,-int(x not in (0,a))),(B,int(x in (0,a)))):
            check(comp(F,F,a,a,x)==[s*(j==x) for j in range(8)])
def bracket(F,x):
    return [p-q for p,q in zip(comp(F,F,1,2,x),comp(F,F,2,1,x))]
check(bracket(A,4)[7]==-2 and not any(bracket(B,4)) and bracket(B,2)[1]==1)
print("all basis projector identities and the two independent bracket tests passed")
