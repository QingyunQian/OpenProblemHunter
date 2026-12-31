"""Amplitude diagnostics in the two moving orthonormal directions."""
from math import cos,pi,sqrt,exp

def check(R,ny=24,T=.2):
    total,asym,err=0.,0.,0.
    for j in range(ny):
        c=cos(2*pi*j/ny)
        A=1-.5*c
        # e1=(1,0,-1)/sqrt(2), e2=(-b,2,-b)/sqrt(2D).
        def rhs(t,Z):
            x,y,s=Z
            b=1-c*t
            d=2+b*b
            vx=x/sqrt(2)-b*y/sqrt(2*d)
            vy=2*y/sqrt(2*d)
            return (x+R*y/sqrt(d)-c*vy/sqrt(2),
                    y-R*x/sqrt(d)+c*vy*b/sqrt(2*d),c*vx*vy/2)
        Z=(A,0.,0.)
        n=R*4
        dt=T/n
        add=lambda X,Y,h:tuple(x+h*y for x,y in zip(X,Y))
        for k in range(n):
            t=k*dt
            a=rhs(t,Z)
            b=rhs(t+dt/2,add(Z,a,dt/2))
            d=rhs(t+dt/2,add(Z,b,dt/2))
            f=rhs(t+dt,add(Z,d,dt))
            Z=add(Z,[x+2*y+2*z+w for x,y,z,w in zip(a,b,d,f)],dt/6)
            h=t+dt/2
            B=1-c*h
            D=2+B*B
            asym-=dt*c*B*A*A*exp(2*h)*sqrt(3/D)/(4*D*ny)
        total+=Z[2]/ny
        err=max(err,abs(Z[0]**2+Z[1]**2-A*A*exp(2*T)*sqrt(3/(2+(1-c*T)**2))))
    print(R,*("%.8g"%x for x in (total,asym,err)))
    return abs(total-asym),asym
print("R, integrated work, averaged work, max energy error")
for R in (16,64,256,1024):
    diff,work=check(R)
assert diff<.0005 and work>.2/48
print("initial averaged work 1/24, viscous loss 1/48")
