from math import ceil,log,cosh
for L in (10**4,10**6,10**8):
    w=ceil(L**.75)
    t=w*w/(128*log(L))
    u=w/(4*t)
    logprob=-u*w+2*t*(cosh(u)-1)
    if u>1 or logprob> -16*log(L) or 4*w>=L:raise ArithmeticError
    coverage=(L-4*w)*(L-4*w-1)/L**2
    print(L,round(coverage,6),round(t,4))

# Count exceptional bonds explicitly with periodic seams.
from math import exp
for L0 in (325,512,625):
    w0=ceil(L0**.75)
    def inside(x,y):return 2*w0<=x<L0-2*w0 and 2*w0<=y<L0-2*w0
    M=2*sum(not (inside(x,y) and inside((x+dx)%L0,(y+dy)%L0))
            for x in range(L0) for y in range(L0) for dx,dy in ((1,0),(0,1)))
    if M!=4*(L0**2-(L0-4*w0)*(L0-4*w0-1)) or M>36*L0*w0:raise ArithmeticError
for L in (10**4,10**8,10**12):
    w=ceil(L**.75)
    t=w*w/(128*log(L))
    M=4*(L**2-(L-4*w)*(L-4*w-1))
    lam=L**(-13/4)
    x=M*lam*t
    if not 0<1-exp(-x)<=x<=36*L*w*lam*t:raise ArithmeticError
    print("L and positive-rate proposal budget",L,round(x,9))
