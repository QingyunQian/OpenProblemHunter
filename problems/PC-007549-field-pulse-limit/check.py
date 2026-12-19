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

from math import exp, pi
for k in (0, 1, 10, 100):
    A=[[0,0,1,0],[0,0,0,1],[-k*k-2,-g,0,0],[-g,-k*k-1,0,0]]
    O=[[0]*4 for _ in range(4)]
    O[1][3],O[3][1]=1,-1
    F,G=mul(A,O),mul(O,tr(A))
    L=[0,0,D,g*g/(4*D)]
    v=[0,0,D**.5,-.5j*g/D**.5]
    for i in range(4):
        for j in range(4):
            if abs((i==j)*L[i]-.5j*(F[i][j]+G[i][j])-v[i]*v[j].conjugate())>1e-12: raise ArithmeticError
# Integrated trace of the position noise for tests exp(-k^2/2), t=1.
def noise(L,K):
    n=int(K*L/(2*pi))
    s=0.
    for j in range(-n,n+1):
        k=2*pi*j/L
        for z in (-1,1):
            r=(.25+g*g)**.5
            w=(k*k+1.5+z*r)**.5
            a=.5*(1+z*.5/r)
            s+=exp(-k*k)*(a*D+(1-a)*g*g/(4*D))*(.5-sin(2*w)/(4*w))/w**2
    return s/L
for L in [8,16,32,64]:
    y=noise(L,8)
    if not (y>0 and abs(y-noise(L,5))<1e-10 and abs(noise(64,8)-noise(32,8))<1e-11): raise ArithmeticError
    print("box",L,"trace %.12g"%y)
