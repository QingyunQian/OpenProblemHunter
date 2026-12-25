def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,sqrt,pi
a,b,c,d=.8,.55,.35,1.3
def kernel(x,y,z):
    s=x*x+y*y+z*z
    f=g=h=l=0.
    for j in range(14,0,-1):
        r=-1/((2*j)*(2*j+1))
        f,g,h,l=r*(1+s*f),r*(f+s*g),r*(2*g+s*h),r*(3*h+s*l)
    return 1+s*f+2*(f+s*g)+4*x*x*(2*g+s*h),2*z*(f+s*g+2*(2*g+s*h)+4*x*x*(3*h+s*l))
def mesh(n):
    w=[(1-abs((2*i+1)/n-1))*2/n for i in range(n)]
    q=[(2*j/n,sum(w[i]*w[i+j] for i in range(n-j))) for j in range(n)]
    p=m=0.
    for x,u in q:
        for y,v in q:
            for z,h in q:
                f=2*u*v*h*(2 if x else 1)*(2 if y else 1)
                for i in ((-1,1) if z else (1,)):
                    p+=f*kernel(a*x,b*y,c*z*i)[0]
                    m-=f*kernel(a*x,b*y,d+c*z*i)[1]
    return p,m
def sinc(t):return sin(t)/t if t else 1
def far(n):
    p=m=0.
    for j in range(n):
        z=(2*j+1)/n-1
        for i in range(2*n):
            x=sqrt(1-z*z)*cos(pi*i/n)
            y=sqrt(1-z*z)*sin(pi*i/n)
            f=(1-x*x)*(1+sin(z*d))*(sinc(a*x/2)*sinc(b*y/2)*sinc(c*z/2))**4/n**2
            p+=f;m+=z*f
    return p,m
for n in (4,8,16,32):
    p,m=mesh(n)
    print(n,'%.8f %.8f'%(p,m))
for n in (120,240,480):
    u,v=far(n)
    print(n,'%.8f %.8f'%(u,v))
check(abs(p/u-1)<1e-4 and abs(m/v-1)<1e-4)
check(abs(kernel(0,0,0)[0]-2/3)<1e-14 and kernel(0,0,0)[1]==0)
check(abs(((p+.8*m)**2-(m+.8*p)**2)/.36-p*p+m*m)<1e-12)

from math import sin,cos,sqrt,pi
for B in (1.7,5.,100.):
    cap=1/sqrt(B*B-1/.8**2)
    v=max(abs(sin(pi*j/10000))/(B-abs(cos(pi*j/10000))/.8) for j in range(10001))
    check(v<=cap+1.e-12 and cap-v<1.e-6)
    print('background multiplier',B,'speed bound %.8f'%cap)
