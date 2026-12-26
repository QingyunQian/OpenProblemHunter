"""Integer tests. No dependencies and no assert statements lost in optimized mode."""
from collections import defaultdict
from itertools import product

def require(condition):
    if not condition:
        raise ArithmeticError("constraint failed")

# Each table has a common denominator den. Settings and outcomes are bits.
def tests(D,den,entry,original):
    total=0
    for x,y in product(range(2),repeat=2):
        A,B,obs=defaultdict(int),defaultdict(int),defaultdict(int)
        for a,b,r,s in product(range(2),range(2),range(D),range(D)):
            M=[[entry(x,y,a,b,r,s,k,l) for l in range(D)] for k in range(D)]
            for k,l in product(range(D),repeat=2):
                v=M[k][l]
                require(v>=0 and v==M[k][0]+M[0][l]-M[0][0])
                A[a,r,k,l]+=v
                B[b,s,k,l]+=v
                total+=v
            obs[a,b]+=M[r][s]
        for a,b in product(range(2),repeat=2):
            require(obs[a,b]==original(x,y,a,b))
        # Examples here have uniform single-lab marginals when the
        # opposite laboratory returns a depolarizing channel.
        for v in list(A.values())+list(B.values()):
            require(v*2*D==den)
    require(total==4*D*D*den)
    print("D =",D,"entries =",16*D**4,"all checks passed")

def gyni(D):
    # Scale P,U,V,N by 2(D+1).
    d=2*(D+1)
    P,U,V,N=[2*D,0,0,2],[D+1,0,D-1,2],[D+1,D-1,0,2],[2,D-1,D-1,2]
    def entry(x,y,a,b,r,s,k,l):
        i=2*(a^y)+(b^x)
        if r==k and s==l: return (D-1)*P[i]
        T=U if r==k else V if s==l else N
        return D*T[i]-P[i]
    tests(D,d*(D-1)*D*D,entry,
          lambda x,y,a,b:P[2*(a^y)+(b^x)]*(D-1)*D*D)
    require(P[0]*(D+1)==D*d)

# Real Choi vectors. Order (input,output), norm denominators absorbed
# in w. x=0 measures Z and prepares the result, x=1 is a mixture of
# two coherent unitaries, identity and Hadamard.
ops=[[(4,[1,0,0,0]),(4,[0,0,0,1])],
     [(2,[1,0,0,1]),(1,[1,1,1,-1])]]
def moments(x,a,tag):
    w,v=ops[x][a]
    t=[w*0]*4
    for i,j in product(range(2),repeat=2):
        t[2*i+(j^(tag&1))]=v[2*i+j]*(-1)**(j*(tag>>1))
    return tuple(w*u for u in (sum(z*z for z in t),
        sum((-1)**(i%2)*z*z for i,z in enumerate(t)),
        sum((-1)**(i//2)*z*z for i,z in enumerate(t)),
        2*(t[0]*t[2]-t[1]*t[3])))

def quantum():
    # W_Q=(I + 3/5 Z_Aout Z_Bin + 4/5 Z_Ain X_Bin Z_Bout)/4.
    # The Pauli terms anticommute. Each vanishes on a channel pair.
    # Use different setting menus on the two sides by swapping axes
    # on Bob's input with a real Hadamard for the first instrument.
    def raw(x,y,a,b,k,l):
        A=moments(x,a,k)
        B=moments(y,b,l)
        if y==0:
            B=(B[0],B[1],0,(-1)**b*B[1])
        return 5*A[0]*B[0]+3*A[1]*B[2]+4*A[2]*B[3]
    tests(4,20*16*16,lambda x,y,a,b,r,s,k,l:raw(x,y,a,b,r^k,s^l),
          lambda x,y,a,b:16*raw(x,y,a,b,0,0))

if __name__=="__main__":
    print("quantum instrument lift")
    quantum()
    print("GYNI equality family")
    for d in [2,3,4,5,8,12,16]:
        gyni(d)
