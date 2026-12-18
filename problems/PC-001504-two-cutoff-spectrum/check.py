from math import sqrt
def first(w,N,parity):
    ns=list(range(parity,N+1,2))
    lo,hi=0.,10.
    for _ in range(58):
        z=(lo+hi)/2
        prev=1.
        for n in ns:
            pivot=w*(n+.5)+(2*n+1)/(4*w)-z-(n*(n-1)/(16*w*w*prev) if n>1 else 0)
            if pivot<=0:break
            prev=pivot
        else:
            lo=z
            continue
        hi=z
    return (lo+hi)/2
for d in (3,4):
    w=(d-2)/2
    err=[]
    for N in (6,12,24,48):
        gap=first(w,N,1)-first(w,N,0)
        err.append(abs(gap-sqrt(w*w+1)))
    if err[-1]>1e-8 or err[1]>err[0] or err[2]>err[1]:raise ArithmeticError
    print(d,err,"delta at K=16 E=4",1/((17+w)**2+1-4))
