if not __debug__:
    raise SystemExit("Enable assertions")
from random import Random
from math import exp, log
rng=Random(2527)
U=rng.random
# Each replicate is a line with free boundaries and shared drive history.
def run(a,n,lam,d,R=180,L=12000):
    eps=.08
    se=kept=full=dist=right=anchors=0
    r=5
    for _ in range(R):
        b=[d*U()for _ in range(n)]
        s=0
        for j in range(L):
            s+=1
            if j+1<L and U()<=a:continue
            anchors+=1
            u,v=U(),U()
            def cycle(x,c):
                if c>=u:x=True
                if c>=v:x=False
                return x
            x=False
            for _ in range(3):x=cycle(x,a)
            y=False
            full+=s*int(x)
            if a-eps<u<=a:se+=s*int(x)
            for c in b:
                if x==y:break
                x=cycle(x,c)
                y=cycle(y,c)
                if lam and U()<1-exp(-s*lam):x=y=False
            if x!=y:
                if a-eps<u<=a:
                    kept+=s
                    dist+=max(0,s-r)
                if a<u<=a+eps:right+=s
            s=0
    z=exp(-n*lam)
    w=a*z
    def J(u):
        if not d or not n:return u
        return (min(u,d)**(n+1)/(n+1)/d**n+max(u-d,0))
    pred=(1-a)**3*z/(1-w)**2*(J(a)-J(a-eps))
    obs=kept/(L*R)
    assert right==0 and abs(anchors/(L*R)-(1-a))<.003
    assert abs(full/(L*R)-a*(1-a))<.004
    assert abs(se/(L*R)-eps*(1-a))<.002
    assert abs(obs-pred)<.002 and abs(dist/kept-w**r)<.045,(kept,obs,pred,dist/kept,w**r)
    print('%.2f %d %.3f %.2f | %.6f %.6f | %.4f %.4f | %.3f'%(a,n,lam,d,pred,obs,w**r,dist/kept,-1/log(w)))
for a in (.6,.85,.95):
    for n,lam,d in [(0,0,0),(6,.012,0),(6,0,a+.02),(6,.012,a-.12)]:
        run(a,n,lam,d,R=1080 if a>.9 else 180)
