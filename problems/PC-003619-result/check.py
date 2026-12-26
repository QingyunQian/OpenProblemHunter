def check(value):
    if not value: raise ArithmeticError("test failed")

def t(x):return (1+(x-1j)*(x-2j)/((x+1j)*(x+2j)))/2
def P(p,n):
    return sum(abs(t((i+.5)/n*.2-.1-p))**2 for i in range(n))/n
for n in (128,512):
    check(abs(P(.01,n)-P(-.01,n))<1e-12)
    l,h=0,.2
    v=P(0,n)
    for _ in range(50):
        m=(l+h)/2
        if v-P(m,n)<.003:l=m
        else:h=m
    check(abs(v-P(h,n)-.003)<1e-12)
    print(n,'threshold %.8f'%h)
for j in range(-100,101):
    x=j/10
    check(abs(abs(t(x))**2-(x*x-2)**2/((x*x+1)*(x*x+4)))<1e-12)

from math import sqrt
for n in (1.,1.7):
    for k in (.001,.1):
        for d in (-.01,.01):
            a,b=complex(n,k)**2,complex(n+d,k)**2
            x=abs(a-b)/sqrt(a.imag*b.imag)
            y=abs(d)*sqrt((2*n+d)**2+4*k*k)/(2*k*sqrt(n*(n+d)))
            check(abs(x-y)<1.e-12)
print('finite index increment with both endpoint losses checked')


# Endpoint optimization and separated-pattern refinement.
z=1/sqrt(3)
check(abs(2*z*(1-z*z)-4/(3*sqrt(3)))<1e-14)
for x in [j/80 for j in range(81)]+[z]:
    for y in [j/80 for j in range(81)]+[z]:
        u,v=sqrt(1-x*x),sqrt(1-y*y)
        check((x+y)*u*v<=4/(3*sqrt(3))+1e-14)
        for a,b,c,d in [(1,2,3,4),(0,1,0,1),(1,0,1,2)]:
            bound=2*a*c+3*sqrt(3)/4*(a*d+b*c)+4*b*d/(3*sqrt(3))
            check((x+y)*(a+b*u)*(c+d*v)<=bound+1e-13)
            check(bound<=2*(a+b)*(c+d))
print("power coefficient %.9f weak-loss floor %.9f"%(2/(3*sqrt(3)),9*sqrt(3)/2))
