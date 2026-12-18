from fractions import Fraction as Q
import math
r=Q(2,11); x=Q(11,2)-r
D=3*x*x/(1+x)-Q(25,2)
G=(Q(2,3)+r*4/25)/(D+Q(1,50))
B=(4-G/(2*r))*2/25
Y=3*G/(1+x)
H=(3*G/2+3*B)/(r+Q(1,2))
print('r x D A B Y W')
for z in (r,x,D,G,B,Y,H):print(z,float(z))
u=(-1+math.sqrt(1+4*x))/4*float(Y)
v=(-(4*u+Y)+math.sqrt((4*u+Y)**2-12*u**2))/2
z=(6*G-4*r*H+math.sqrt((4*r*H-6*G)**2-16*(3*G**2/4-2*r*H**2)))/8
print("U,V,Z,U+V,portal derivative",u,v,z,u+v,2*Y+2*r*H-3*G+4*z+4*v+8*u)
if (Q(2,3)+25*G/2+r*B/2-x**2*Y)!=0 or -4+25*B/2+G/(2*r)!=0: raise ArithmeticError
def box(q,l,u):
    if not Q(l)<q<Q(u): raise ArithmeticError((l,q,u))
def bracket(f,l,h):
    l,h=Q(l),Q(h)
    if not f(l)<0<f(h): raise ArithmeticError((l,h))
    return l,h
box(G,'.7328','.7330')
box(B,'.1587','.1589')
box(Y,'.3479','.3481')
box(H,'2.310','2.312')
ul,uh=bracket(lambda t:8*t*t+4*Y*t-2*x*Y**2,'.32356','.32358')
def f(v,u):return 4*v*v+16*u*v+12*u*u+4*Y*v
vl,vh=Q('-.222'),Q('-.220')
if not 16*vl+24*ul>0 or not 8*vl+16*ul+4*Y>0 or not f(vl,uh)<0<f(vh,ul):raise ArithmeticError
zl,zh=bracket(lambda t:4*t*t+(4*r*H-6*G)*t+3*G**2/4-2*r*H**2,'1.046','1.048')
d=[2*(1+x)*Y,2*(r+Q(1,2))*H,16*ul+4*Y,8*vl+16*ul+4*Y,8*zl+4*r*H-6*G,2*Y+2*r*H-3*G+4*zl+4*vl+8*ul]
det=4*G**2*B**2*(-25*D/2-Q(1,4))
if min(d)<=0 or d[-1]<=5 or det>=0 or ul+vl<=Q(1,10): raise ArithmeticError
print("rigorous lower bounds on fast diagonal",*d)
print("exact reduced determinant",det)
for k in (30,100,300,1000,3000):
    N=2*k*(11*k-12)
    M=4*k*k
    n=(11*k+2)*(11*k-12)-M
    reps=[(+1,+1,1),(-1,0,M),(0,-1,N),(+1,0,n),(-1,0,n)]
    for a,b in [(0,1),(1,0)]:
        cubic=sum(row[a]*row[2]*((N,M)[b] if row[b] else 1) for row in reps)
        if cubic: raise ArithmeticError("anomaly")
    if Q(n+M,N)-Q(11,2)!=Q(1,k) or Q(N,M)-Q(11,2)!=Q(-6,k):raise ArithmeticError
print("anomalies and tunings passed")
