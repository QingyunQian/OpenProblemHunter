from math import ceil,log,cosh
for L in (10**4,10**6,10**8):
    w=ceil(L**.75)
    t=w*w/(128*log(L))
    u=w/(4*t)
    logprob=-u*w+2*t*(cosh(u)-1)
    if u>1 or logprob> -16*log(L) or 4*w>=L:raise ArithmeticError
    coverage=(L-4*w)*(L-4*w-1)/L**2
    print(L,round(coverage,6),round(t,4))
