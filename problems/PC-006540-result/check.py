def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt, exp, cos, sin
from random import Random
from statistics import mean, stdev

k,c=1.6,2.0
fields=(-.08,-.04,0.,.04,.08)
batches,draws=24,12000

def run(seed,direct):
    rnd=Random(seed)
    def pair():
        a,b=rnd.gauss(0.,1.),rnd.gauss(0.,1.)
        return (a/sqrt(2)+b/sqrt(10), a/sqrt(2)-b/sqrt(10))
    for j in range(batches):
        nums=[0.]*5
        dens=[0.]*5
        sx=sd=sll=sl=ss=ct=0
        for _ in range(draws):
            x,z=pair()
            y,w=pair()
            if not direct and .1*x*z+y*w<=0:
                continue
            u,v=pair()
            a,b=cos(k*u),cos(k*v)
            e=1.5*(x*x+z*z)-2*x*z
            d=a*cos(k*x)+b*cos(k*z)
            if not direct:
                dd=k*c*(a*x*sin(k*x)+b*z*sin(k*z))
                score=2*c*(e-1)-4*d
                sx+=d
                sd+=dd
                sl+=score
                sll+=d*score
                ss+=d*d
                ct+=1
            for i,h in enumerate(fields):
                if direct:
                    if exp(2*c*h)*.1*x*z+y*w<=0:
                        continue
                    f=d
                    weight=exp(-4*h*d)
                else:
                    t=exp(-c*h)
                    f=a*cos(k*t*x)+b*cos(k*t*z)
                    weight=exp(-2*c*h+(1-t*t)*e-4*h*f)
                nums[i]+=weight*f
                dens[i]+=weight
        vals=[a/b for a,b in zip(nums,dens)]
        if not direct:
            vals.extend([(sd+sll)/ct-sx*sl/ct**2,-4*(ss/ct-(sx/ct)**2)])
        yield vals
def stats(xs):
    return mean(xs),stdev(xs)/sqrt(len(xs))
def report(tag,vals):
    print(tag,*(format(x,'.5f') for x in vals))
def quad(x):
    return (x[4]+x[0]-2*x[2])/(2*.08**2)
def slope(x):
    return (x[3]-x[1])/.08
s=list(run(10191,False))
d=list(run(84657,True))
for i,h in enumerate(fields):
    p,ep=stats([v[i] for v in s])
    q,eq=stats([v[i] for v in d])
    report("field", [h,p,ep,q,eq])
    check(abs(p-q)<6*sqrt(ep**2+eq**2))
for title,f in [('central .04',slope),('quadratic .08',quad)]:
    report(title,[*stats([f(x) for x in s]),*stats([f(x) for x in d])])
report("linear full and fixed",[*stats([x[5] for x in s]),*stats([x[6] for x in s])])
report("paired linear correction",stats([x[5]-x[6] for x in s]))
