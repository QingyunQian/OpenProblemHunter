def tr(A): return list(zip(*A))
def mul(A,B): return [[sum(x*y for x,y in zip(r,c)) for c in tr(B)] for r in A]
from math import sin,cos
g=.4
D=.7
def run(n):
    h=1/n
    def step(v):
        q,p,f,r=v
        p-=h*(2*q+g*f)
        r-=h*g*q
        return [q+h*p,p,cos(h)*f+sin(h)*r,cos(h)*r-sin(h)*f]
    A=tr([step([int(i==j) for j in range(4)]) for i in range(4)])
    S=[[0]*4 for _ in range(4)]
    for _ in range(n):
        S=mul(mul(A,S),tr(A))
        for w,z in [(D,[h,1,0,0]),(g*g/(4*D),[0,0,sin(h),cos(h)])]:
            for i in range(4):
                for j in range(4): S[i][j]+=h*w*z[i]*z[j]
    return S
def dist(a,b): return max(abs(x-y) for r,s in zip(a,b) for x,y in zip(r,s))
a,b,c=map(run,[100,200,400])
if dist(b,c)>.6*dist(a,b): raise ArithmeticError
for x in [-4,.25,3]:
    u,v=.7,-.3
    if abs(((x+g*u)**2+(x+g*v)**2)/4-(x+g*(u+v)/2)**2/2-g*g*(u-v)**2/8)>1e-13: raise ArithmeticError
print("covariance differences %.9g %.9g"%(dist(a,b),dist(b,c)))
