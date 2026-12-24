def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sin,cos,sqrt,factorial,log
p,k,g=.23,.85,1.17
u=0.
def reduced(X):
    x,y,z,s,B,q,R=X
    return [2*u*z,-2*u*z-k*(y-p),u*(y-x)-k*z/2,-u*B,u*s-k*B/2,-u*R-k*q+k*(1-2*p)*s,u*q-k*R/2]
def full(A):
    D=[0j]*16
    for i in range(4):
        for j in range(4):
            a,b=i%2,j%2
            h=0j
            if i in (1,2):h-=1j*u*A[4*(3-i)+j]
            if j in (1,2):h+=1j*u*A[4*i+3-j]
            h+=k*((p if a else 1-p)*A[(i^1)*4+(j^1)] if a==b else 0)
            h-=k*((1-p)*(a+b)+p*(2-a-b))*A[i*4+j]/2
            D[i*4+j]=h
    return D
def step(F,V,h):
    # Taylor series for constant affine ODE by differences
    f0=F([0]*len(V))
    Y=V[:]
    W=F(V)
    for j in range(1,39):
        W=[a*h/j for a in W]
        Y=[a+b for a,b in zip(Y,W)]
        W=[a-b for a,b in zip(F(W),f0)]
    return Y
X=[.5,0.,0.,1.,0.,1.,0.]
states=[[float(j==index) for j in range(16)] for index in [0,10,8]]
elapsed=0.
for u,h in [(0,.1),(.83,.46),(-.7,.2),(-1.1,.32),(.13,.41)]:
    elapsed+=h
    X=step(reduced,X,h)
    states=[step(full,A,h) for A in states]
    a,b,c=states
    M=[(v+w)/2 for v,w in zip(a,b)]
    x,y,z,s,B,q,R=X
    check(abs(x-M[10]-M[15])<1e-13 and abs(y-M[5]-M[15])<1e-13)
    check(abs(M[6]-1j*z)<1e-13 and abs(M[15]-x*y+z*z)<1e-13)
    check(abs((x-p)*(y-p)-z*z+p*(.5-p)*exp(-k*elapsed))<1e-13)
    check(abs(B*B-(b[5]+b[15]-a[5]-a[15]))<1e-13)
    check(abs(c[4]+c[14]+1j*R)<1e-13)
    check(abs(s-c[8]-c[13])<1e-13 and abs(q-c[8]+c[13])<1e-13)
    print("t %.3f F %.9f trace offset %.9f"%(elapsed,(1+B*B-2*R*sin(g*elapsed))/4,x+y-2*p))
