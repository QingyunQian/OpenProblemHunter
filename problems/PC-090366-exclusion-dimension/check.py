"""Exhaust all ordered lifts at two offsets for small exclusion rings.
Use integer heights with steps +/-1, so a corner jump has size two.
No dependencies. Exceptions are active with python -O.
"""
from itertools import combinations
from math import sqrt
def heights(n):
    for state in combinations(range(n),n//2):
        h=[0]
        for i in range(n-1):
            h.append(h[-1]+(1 if i in state else -1))
        flips=tuple((h[i-1]+h[(i+1)%n]-2*h[i])//2 for i in range(n))
        yield h,flips

def cover(f):
    # Shortest length m for which all longer intervals have
    # at least length/16 active corners.
    n=len(f)
    m=1
    for i in range(n):
        total=0
        for j in range(n):
            total+=bool(f[(i+j)%n])
            if 16*total<j+1: m=max(m,j+2)
    return m

for n in (6,8,10):
    states=list(heights(n))
    rows=[(v,f,cover(f)) for v,f in states]
    count=0
    for v,f,m in rows:
        for w,g in states:
            delta=[(x-y)//2 for x,y in zip(v,w)]
            for shift in (0,1):
                b=shift-min(delta)
                gap=[x+b for x in delta]
                jumps=[]
                for i,(a,c) in enumerate(zip(f,g)):
                    if a==c and gap[i]==0: continue
                    if a:
                        if gap[i]+a<0: raise ArithmeticError("top")
                        jumps.append(a)
                    if c:
                        if gap[i]-c<0: raise ArithmeticError("bottom")
                        jumps.append(-c)
                area=sum(gap)
                if sum(jumps)!=0: raise ArithmeticError("drift")
                count+=1
                if not area:
                    if jumps: raise ArithmeticError("zero not absorbing")
                    continue
                rate=len(jumps)
                if rate==0 or area>rate*(16*max(gap)+m*m):raise ArithmeticError("activity")
                drift=sum(sqrt(area+j)-sqrt(area) for j in jumps)
                if drift>-rate/(32*area**1.5):raise ArithmeticError("drift of square root")
    print("L",n,"ordered lifted pairs checked",count)
