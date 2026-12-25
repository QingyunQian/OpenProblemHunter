def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,pi
def zeros(n):
    for j in range(n):
        l,r=(j+.3)*pi,(j+1)*pi
        def fn(t):return (t*t-2)*sin(t)+2*t*cos(t)
        for _ in range(56):
            s=(l+r)/2
            if fn(l)*fn(s)>0:l=s
            else:r=s
        check(abs(fn((l+r)/2))<1e-7)
        yield (l+r)/2
B=15.68
roots=list(zeros(96))
def alpha(w,a,loss=1,count=48):
    t=(a/100)**3
    d=0
    for u in roots[:count]:
        x=sum(p*p/((v*u/a)**2-w*w-1j*loss*g*w) for p,g,v in [(60.9,1.99,1130),(10.7,6.67,199)])
        d+=2*x/(3*(u*u-2)*(1+x/B))
    return (B-1)/(B+2)+t*(3/(B+2))**2*d/(1-d*(2-2*t*(B-1)/(B+2))/B)
for a in (100,90,80,70):
    for k in (48,96):
        def y(j):return j*.01*alpha(j*.01,a,1,k).imag
        t=[y(j) for j in range(1702)]
        j=next(j for j in range(1,1100) if t[j-1]<t[j]>t[j+1])
        b=next(i for i in range(j,1700) if t[i-1]>t[i]<t[i+1])
        area=.01*(sum(t[:b])+t[b]/2)
        check(t[j]>t[b]>0 and area>0)
        print(a,k,j,b,'%.6f %.6f %.6f'%(t[j],area,1-t[b]/t[j]))

# Piecewise linear radial fields, lumped reaction and angular terms.
def radial(w,n,loss_e,loss_h):
    h=1/n
    pe,ph=(60.9/11.30)**2/B,(10.7/1.99)**2/B
    le,lh=w*(w+1.99j)/11.30**2,w*(w+6.67j)/1.99**2
    def coefficients(r):
        u=max(0,5*r-4)
        return 1-loss_e*u*u,1-loss_h*u*u
    def flux(j):
        z=(j+.5)*h
        x,y=coefficients(z)
        c=z*z/h
        return c,x*c,y*c
    p,q,r=flux(0)
    A=C=D=E=F=G=H=I=J=0
    for j in range(1,n+1):
        z=j*h
        t=h if j<n else h/2
        m=t*z*z
        x,y=coefficients(z)
        u,v,k=flux(j) if j<n else (0,0,0)
        a=p+u+2*t+m*(pe*x+ph*y)-p*p*A+(2/B if j==n else 0)
        b=-m*pe*x-p*q*C
        c=-m*ph*y-p*r*D
        d=m*x*le-q*p*E
        e=q+v+2*t*x-m*x*le-q*q*F
        f=-q*r*G
        g=m*y*lh-r*p*H
        s=-r*q*I
        l=r+k+2*t*y-m*y*lh-r*r*J
        det=a*(e*l-f*s)+b*(f*g-d*l)+c*(d*s-e*g)
        A,C,D=(e*l-f*s)/det,(c*s-b*l)/det,(b*f-c*e)/det
        E,F,G=(f*g-d*l)/det,(a*l-c*g)/det,(c*d-a*f)/det
        H,I,J=(d*s-e*g)/det,(b*g-a*s)/det,(a*e-b*d)/det
        p,q,r=u,v,k
    return 1-3*A/B
def profile(n,de,dh,step):
    yy=[0.]
    for i in range(1,round(16/step)):
        w=i*step
        yy.append(w*radial(w,n,de,dh).imag)
        check(yy[-1]>0)
        if i>2 and yy[-3]>yy[-2]<yy[-1]:
            break
    else:raise ArithmeticError('no first trough')
    k=i-1
    j=max(range(k),key=yy.__getitem__)
    check(0<j<k)
    def quadratic(j):
        a,b,c=yy[j-1:j+2]
        r=(a-c)/(2*(a-2*b+c))
        return (j+r)*step,b+(c-a)*r/4
    peak,height=quadratic(j)
    trough,low=quadratic(k)
    area=step*(sum(yy[:k])+yy[k]/2)+(trough-k*step)*low
    return peak,trough,height,area,1-low/height
for de,dh in [(0,0),(.90,-.25),(.90,0),(0,.90)]:
    last=None
    for n,step in [(80,.04),(160,.02),(320,.01)]:
        row=profile(n,de,dh,step)
        print('graded',de,dh,n,step,' '.join('%.6f'%a for a in row),flush=True)
        if n==320:
            check(all(abs(row[i]-last[i])<eps for i,eps in [(0,.0002),(3,.0002),(4,.00004)]))
            if de==dh==0:
                check(abs(row[0]-4.75)<.003 and abs(row[3]-.48291)<.0001 and abs(row[4]-.34933)<.00002)
                for w in (2.,4.75,7.,10.):
                    check(abs(radial(w,n,0,0)-alpha(w,100,1,96))<.00004)
            if de: check(row[3]>.55)
            if dh>0: check(row[4]<.33)
        last=row
