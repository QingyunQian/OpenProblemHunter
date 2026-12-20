if not __debug__:
    raise SystemExit("Enable assertions")
# Cross-check the finite pulse instrument, including a noncommuting
# covariance matrix in mode space. hbar=1.
from math import exp,pi,sqrt
from cmath import exp as cexp
def check(g1,g2,r):
    x,y=(.8,-.5),(-.6,.2)
    v=(-1.5,-.4)
    h=.4
    g=((g1,r),(r,g2))
    det=g1*g2-r*r
    gi=((g2/det,-r/det),(-r/det,g1/det))
    def q(a,m):return sum(a[i]*m[i][j]*a[j]for i in range(2)for j in range(2))
    d=[a-b for a,b in zip(x,y)]
    vd=[a*b for a,b in zip(v,d)]
    D=q(d,g)/4+q(vd,gi)
    opt=sum(abs(a)*b*b for a,b in zip(v,d))
    assert D>=opt-1.e-12
    gap=[sum(g[i][j]*d[j]/2 for j in range(2))+vd[i] for i in range(2)]
    assert abs(D-opt-q(gap,gi))<1e-12
    phase=sum(a*(b*b-c*c) for a,b,c in zip(v,x,y))/2
    target=cexp(-h*(D/2+1j*phase))
    val=0j
    step=.15
    for i in range(-110,111):
        for j in range(-110,111):
            p=(step*i,step*j)
            u=[a-b for a,b in zip(p,x)]
            w=[a-b for a,b in zip(p,y)]
            val+=exp(-h*(q(u,g)+q(w,g))/4)*cexp(-1j*h*sum(a*b for a,b in zip(p,vd)))
    val*=step**2*h*sqrt(det)/(2*pi)
    assert abs(val-target)<1e-11
    print('D, minimum, real and imaginary multiplier',*(round(z,7) for z in (D,opt,val.real,val.imag)))
check(3,.8,0)
check(3,.8,.5)
check(1.5,2,-.3)
