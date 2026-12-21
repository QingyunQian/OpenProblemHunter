from kernel import *
def canon(E,x):
    d=degrees(E)
    return min(tuple(sorted((min(p[i],p[j]),max(p[i],p[j]),t) for (i,j),t in zip(E,x))) for p in perms([d[i] for i in range(len(d))]) if relabel(E,p)==E)
def lengths(E,m):
    L=lower(E)
    def more(x,free):
        i=len(x)
        if i==len(E):
            if free==0:yield x
            return
        lo=max(L[i],x[-1] if i and E[i]==E[i-1] else 0)-L[i]
        if i==len(E)-1:
            if free>=lo:yield x+(free+L[i],)
        else:
            for t in range(lo,free+1):
                yield from more(x+(t+L[i],),free-t)
    yield from more((),m-sum(L))
def small(r,start,end):
    best={m:(F(-1),set())for m in range(start,end)}
    count=Counter()
    for id,E in enumerate(cores(r)):
        Q=form(E);n=len(E)
        d=lcm(*(t.denominator for row in Q for t in row))
        M=[[int(d*t) for t in row] for row in Q]
        for m in range(max(sum(lower(E)),start),end):
            cur,wins=best[m]
            for x in lengths(E,m):
                count[m]+=1
                z=qval(M,x)
                if z>=cur*d:
                    if z>cur*d:cur,wins=F(z,d),set()
                    wins.add((id,canon(E,x)))
            best[m]=cur,wins
    return best,count
