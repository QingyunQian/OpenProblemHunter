# SPDX-License-Identifier: Apache-2.0
"""A complex five-parameter point specified in the Wu variables."""
import mpmath as mp
mp.mp.dps=90
sqrt=mp.sqrt
nstr=mp.nstr
prod=mp.fprod
b=mp.mpf('.053')
boost=[mp.mpf('.09'),sqrt(2),sqrt(3)]
M=mp.mpc('1.13','0.18')
z=[s*s for s in boost]
B=b*b
q=[M*w for w in z]
X1=sum(q)
X2=sum(q[i]*q[i-1] for i in range(3))
X3=prod(q)
def frame(a):
    A=a*a
    C=prod(sqrt(1+u) for u in z)
    S=prod(boost)
    L=prod(sqrt(1+A*u) for u in z)
    R=prod(sqrt(1+B*u) for u in z)
    t=[];u=[];v=[];n=[]
    for h in boost:
        w=h*h
        c=sqrt(1+w)
        l,r=sqrt(1+A*w),sqrt(1+B*w)
        t.append(M*(c*h*L*R/(l*r)-a*b*C*S*l*r/(c*h)))
        u.append(M*(-a*C*R*h*l/(c*r)+b*S*L*c*r/(h*l)))
        v.append(M*(-b*C*L*h*r/(c*l)+a*S*R*c*l/(h*r)))
        n.append(((t[-1]+u[-1])/(1-A)-(t[-1]+v[-1])/(1-B))/(A-B))
    return t,u,v,n
def eq(a):
    n=frame(a)[-1]
    return mp.re((n[0]-n[1])/M)
a=mp.findroot(eq,(mp.mpf('.25'),mp.mpf('.38')),tol=mp.mpf('1e-74'),maxsteps=500,verify=True)
A=a*a
t,u,v,n=frame(a)
print('a',nstr(a,25),'n/M',*[nstr(mp.re(h/M),12) for h in n])


checks=[]
def test(*arr):
    checks.extend(map(abs,arr))
    assert max(checks)<mp.mpf('1e-36'),nstr(max(checks),10)

X,Y=1-A,1-B
p=X*Y
g=n[0]
c=1+g
l=1/g
r=q[0]-(t[0]+u[0])/X-B*g
t1=1+l*(r-X1)
t0=(p-(1+l*r)**2+l**2*X2)/(2*l)
for i in range(3):
    test((t[i]+u[i])/X-q[i]+r+g*B,(t[i]+v[i])/Y-q[i]+r+g*A,
         t[i]-t0-t1*q[i]-l*q[i]**2)
# Charges in units pi/(4 GN X Y)
C=prod(sqrt(1+h) for h in z)
S=prod(boost)
L=prod(sqrt(1+A*h) for h in z)
R=prod(sqrt(1+B*h) for h in z)
E=M*(C*C*(1/X+1/Y-1)+mp.mpf('.5')-(1+p)*X2/(2*M**2)-(1+(A+B)*p)*X3/M**3)
Ja=M*(a*C*L/X-b*X*S*R)
Jb=M*(b*C*R/Y-a*Y*S*L)
test(E-Ja-Jb-sum(t))
print('Q/M',*[nstr(mp.re(e/M),12) for e in t])
print('J/M',*[nstr(mp.re(e/M),12) for e in [Ja,Jb]])
def P(s):return prod(s+h for h in q)
# Coefficients from the radial function before the BPS change of variables.
poly=[1,1+A+B+X1,A+B+A*B-M-(A+B-M+A*B)*X2/M-4*A*B*X3/M**2,
      A*B-2*A*B*X2/M+X3/M**2*(((a+b)**2-M)*((a-b)**2-M)
          -2*A*B*(M+A+B)+A*A*B*B)+A*B*(X2**2-4*X1*X3)/M**2]
rad=lambda x:mp.polyval(poly,x)
def data(x,y):
    W=(A-y)*(y-B)
    s=x+y
    d=s+r+g*y
    V=1+y-A-B
    U=V+(g*W+t0-t1*s+l*s*s)/d-(1+l)*P(s)/d**2
    Z=W*(s+r+g)/d
    return d,U,Z
def geom(x,y):
    s=x+y
    W=(A-y)*(y-B)
    H=W*(1-y)
    d,U,Z=data(x,y)
    amp=P(s)**(mp.mpf(1)/3)
    f=d/amp
    # Rows in co-rotating coordinates (dt, dphi_1, dphi_2).
    h=(A-y)/(A-B)/X
    k=(y-B)/(A-B)/Y
    m=mp.matrix([[0,h,k]])
    n=mp.matrix([[0,-1/(A-B)/X,1/(A-B)/Y]])
    w=mp.matrix([[1,0,0]])+U*m+Z*n
    R=d*n-c*m
    line=mp.matrix([[1,0,0],[1,1,0],[1,0,1]])
    G=line.T*mp.diag([-(1+x)*(h+k),(x+A)*h,(x+B)*k])*line
    base=mp.matrix([[0,X*h,Y*k]])
    for i in range(3):
        K=mp.matrix([[(h+k)*t[i],h*u[i],k*v[i]]])*line
        den=(s+q[i])*(q[i]-q[i-1])*(q[i]-q[i-2])
        G+=q[i]/den*K.T*K
        F=t1+l*(q[i]-s)+(1+l)*P(s)/(s+q[i])/d
        residual=-K/(s+q[i])+mp.matrix([[1,0,0]])-w*d/(s+q[i])+base-F*m
        test(*residual)
    test(*(G*amp/s+f**2*w.T*w-amp/d**2*(rad(x)*m.T*m+H*R.T*R)))
for x in [1,mp.mpc('0.37','0.08'),3]:
    for i in [1,3,6]:geom(x,B+(A-B)*i/7)
roots=mp.polyroots(poly,maxsteps=250)
for x in roots:
    def lam(y):
        d,U,Z=data(x,y)
        return U*d+c*Z
    L0=lam(B)
    test(lam(A)-L0,lam((A+B)/2)-L0)
    assert abs(L0*mp.diff(rad,x))>mp.mpf('1e-5')
    N=-1/L0
    J1=N*X*(x+r+c*B)
    J2=N*Y*(x+r+c*A)
    temp=2*mp.pi*1j/(N*mp.diff(rad,x))
    for y in (B,(A+B)/2,A):
        h=(A-y)/(A-B)/X
        k=(y-B)/(A-B)/Y
        Psi=sum(((h+k)*t[i]+h*u[i]*(1+J1)+k*v[i]*(1+J2))/(x+y+q[i]) for i in range(3))
        test(temp*(Psi-3-J1-J2)+2*mp.pi*1j)
print('Three simple roots and twist checks passed. Largest residual < 1e-36.')
