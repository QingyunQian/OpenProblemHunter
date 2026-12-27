# SPDX-License-Identifier: Apache-2.0
# Integer polynomial residual enclosure for one complete Kerr pump cycle.
from fractions import Fraction as F

D=10**82
def atan_inv(q):
    return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(92))
# Lower/upper via Machin's formula, 92 (even) terms and first omitted term.
t=16*atan_inv(5)-4*atan_inv(239)
pi=int(D*t)
assert D*(16*F(1,185*5**185)+4*F(1,185*239**185))<1

def stroke(t10,eta10,m,dm,upper=False,M=288,p=40):
    # s = time/stroke duration. Local time coordinate of a step is in [0,1].
    assert 0<=m<=D and dm>=0
    q=[0,0,-D if upper else D,0,D]
    err=trig=0
    den=100*M*D**2
    def coefficient(i):
        # Coefficients of D times the local RHS, with common denominator den.
        xy=dy=zd=0
        for j in range(max(0,i-p),min(i,p)+1):
            x,y,z,s,c=a[j]
            u,v,w,g,f=a[i-j]
            field=20*D*c+eta10*m*z
            xy+=field*v
            dy+=20*D*s*w-field*u
            zd-=20*D*s*v
        sn,cs=a[i][3:] if i<=p else (0,0)
        return [t10*xy,t10*dy,t10*zd,100*D*pi*cs,-100*D*pi*sn]
    for _ in range(M):
        a=[q]
        for i in range(2*p+1):
            b=coefficient(i)
            if i<p:a.append([v//((i+1)*den) for v in b])
            c=a[i+1] if i<p else [0]*5
            residual=[abs(v-(i+1)*den*u) for v,u in zip(b,c)]
            err+=sum(residual[:3])
            trig+=sum(residual[3:])
        q=list(map(sum,zip(*a)))
    # D-scaled norm error of trig and spin. Use |pi - pi_D| < 2/D.
    trig=(trig+den-1)//den+2
    e=(err+den-1)//den+(t10*(20*trig+eta10*dm)+99)//100
    e*=3**((eta10*t10+99)//100)
    h=(D+q[2] if upper else D-q[2])//2
    assert 0<=h<=D
    return h,(e+2)//2
def cycle(t,e):
    P,a=stroke(t,e,D,0)
    R,b=stroke(t,e,P,a)
    L,c=stroke(t,e,D-P,a,True)
    value=(P*(D+R)-(D-P)*L)//(2*D)
    bound=2*a+b+c+1
    assert bound*10**10<D
    return value,bound,P,R,L
if __name__=='__main__':
    print('tau, eta, dx, rigorous radius below 1e-10 before display rounding, P,R,L')
    for t in (20,24,27,40,55,60,80,100,120,130,140,150,160,161,165,170,180,190,200):
        for e in (0,18):
            v,a,P,R,L=cycle(t,e)
            verdict='pass' if (v-a)*10>9*D else 'fail' if (v+a)*10<9*D else 'unresolved'
            if e==18 and t in (24,27,55,60,160):assert verdict=='fail'
            if e==18 and t>=170:assert verdict=='pass'
            if e==0 and t in (24,27,55,60,160):assert verdict=='pass'
            print(t/10,e/10,'%.9f %.1e %.7f %.7f %.7f'%(v/D,a/D,P/D,R/D,L/D),verdict)
