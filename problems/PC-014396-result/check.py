def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp
def bound(t,w,E):
    v=-t*exp(-2*E/w)
    return v-t*t/(w-t),v
for w,left,right in [(1,-.00287,-.00197),(10,-.01237,-.01227)]:
    a,b=bound(.04,w,1)
    c,d=bound(.01,w,1)
    lo,hi=(a-d)/2,(b-c)/2
    check(left<lo<hi<right)
    check((hi<-.006 if w==10 else lo>-.006))
    print(w,'threshold %.10f %.10f'%(lo,hi))
    for nu in [0,.1,3]:
        C=1.;L=1/w**2
        check(abs(1-1/(C*(1/C+L*nu**2))-nu**2/(w**2+nu**2))<1e-12)

for w in [1,10]:
    a,b=bound(.04,w,1)
    c,d=bound(.01,w,1)
    lo,hi=(a-d)/2,(b-c)/2
    bias=-.006
    dist=max(lo-bias,bias-hi)
    check(dist>.00313 and 1-.002/dist>.36)
    check(abs(exp(-(2*w**.5)**2/(2*w**2))-exp(-2/w))<1.e-14)
    print('frequency',w,'signed magnetization lower estimate %.7f'%(1-.002/dist))
