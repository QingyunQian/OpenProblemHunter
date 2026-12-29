import sympy as s
x,p,a,u,h=s.symbols('x p a u h')
b=p-x-a/x
S1=(p*x-x**2-2*a)/2
S2=a*(a-p*x+2*x**2+x)/4
S3=-a**2*x**2*(x+2-p)/(8*(x-p))
c2=-4*S2/(a*x)
c1=16*S1*S3/(a*x)**2
c0=-64*S3**2/(a*x)**3
W=4*S3/(a*x)+(c1/4-S1/2)*u+c2*u**2/2+u**3/2
K=u**3+c2*u**2+c1*u+c0
N=(u-x)*(u**2+b*u+a)*K/4-W**2
B=p+x-1-a/x
C=(4*a-p**2*x+p*x**2)/(x-p)
D=x*(x-4*a/(x-p)**2)
assert s.cancel(K.subs(u,x+h)-(h**3+B*h**2+C*h+D))==0
assert s.cancel((u**2+b*u+a).subs(u,x+h)-(h**2+(B+1)*h+p*x))==0
assert s.cancel(W.subs(u,x))==0
assert s.cancel(4*N/u**2-(u-x)*((u-x)**2+B*(u-x)+p*D/x))==0
y=s.Symbol("y")
G=y**3-S1*y**2+S2*y-S3
dis=s.discriminant(G,y)
delta=B**2*C**2-4*C**3-4*B**3*D-27*D**2+18*B*C*D
assert s.cancel(4096*S3**2*dis/(a*x)**6-delta)==0
poly=s.Poly(s.cancel(delta),a)
assert poly.degree()==3
assert s.cancel(poly.LC()+4*(x-p+2)**2*(p**2-x**2)/(x*(x-p)**4))==0
assert s.cancel(3*x/2+c2-S1/x-(p/2-1))==0
def case(P,X,A):
    row={p:P,x:s.Rational(X),a:s.Rational(A)}
    z=[s.factor(f.subs(row)) for f in [B,C,D,delta,dis]]
    print("p x a",P,X,A,"B C D Delta disc_y",*z)
    assert all(t>0 for t in z[:3]) and all(t>=0 for t in z[3:])
    assert P*s.Rational(X)>0
    if P==-25:
        assert G.subs(row).expand()==((y+13365)**3).expand()
        assert K.subs(row).expand()==((u+162)**3).expand()
    else:
        assert z[3]>0
for args in [(1,"1/100","-1/5"),(2,"1/100","-1/5"),(-1,"-17/25","714/25"),(-25,-135,32670)]:
    case(*args)
print("Global sign identities and four parameter checks passed.")
