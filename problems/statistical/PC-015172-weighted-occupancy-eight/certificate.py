from fractions import Fraction as Q
from math import factorial
L=10**7
def loss(b,h):
    return sum(b**j/factorial(j)*max(0,h/(j+1)-1) for j in range(1,9))
def upper(x):return -((-x.numerator)//x.denominator)
for i in range(1000):
    assert loss(Q(i+1,1000),4/(1+Q(i,1000)))<Q(3,16)
for i in range(1250):
    assert loss(Q(i+1,1000),Q(9,2)/(1+Q(i,1000)))<Q(13,50)
print("low A through 3.5 checked: 1000 cells through B=1, 1250 through B=1.25")
# degree weights are integer percent
def weight(x):
    for r,w in [(Q(9,5),100),(Q(12,5),80),(3,55),(Q(7,2),30),(8,0)]:
        if x<=r:return w
def hull(lines):
    # Keep the lower convex hull of (intercept,slope) pairs.
    st=[]
    for x,y in sorted(lines):
        if st and (x==st[-1][0] or y>=st[-1][1]):continue
        while len(st)>=2:
            a,b=st[-2];c,d=st[-1]
            if (x-c)*(d-b)<(y-d)*(c-a):break
            st.pop()
        st.append((x,y))
    # Independent completeness check. Each discarded point is
    # dominated or lies above a segment between retained points.
    for x,y in lines:
        assert any(a<=x and b<=y for a,b in st) or any(
            a<=x<=c and (y-b)*(c-a)>=(d-b)*(x-a)
            for (a,b),(c,d) in zip(st,st[1:]))
    return st
def certificate(step,dh,dm):
    lines={w:[] for w in [100,80,55,30,0]}
    for i in range(8*step):
        d=Q(i,step);x=d+Q(1,step)
        group=lines[weight(x)]
        a=1;y=0
        group.append((L,0))
        for j in range(1,13):
            cap=x**j/factorial(j)
            if j==12:cap/=1-x/13
            a+=cap
            y+=cap*max(0,1-9/((j+1)*(1+d)))
            group.append((L//a,(L*y)//a))
    lines={w:hull(v) for w,v in lines.items()}
    print("lower envelope sizes",[len(v) for v in lines.values()],flush=True)
    best=10**9
    cases=0
    for i in range(2*dh,9*dh):
        h=Q(i,dh)
        B=9/h-1
        wv=weight(B)
        F=upper(loss(B,h+Q(1,dh))*L)
        U=int((Q(3,4) if B<=3 else Q(3,5))*8*(h-Q(1,2))*L)
        for m in range(dm):
            P=wv*dm
            den=100*(m+1)
            val={w:min(U*x*den+P*L*y for x,y in seg)//(den*L) for w,seg in lines.items()}
            # slope on weights w*dm minus 100*m, integer in units 1/L
            s=max([0]+[(F+1000-v)//(100*m-w*dm)+1 for w,v in val.items() if w*dm<100*m])
            gaps=[v-F-s*(w*dm-100*m) for w,v in val.items()]
            margin=min(min(gaps)-1000,F-s*100*(dm-m))
            cases+=1
            if margin<best:best=margin;arg=i,m,F,s,val,gaps
    print("mesh",step,dh,dm,"cells",cases,"minimum extra slack",best)
    if best<0:print(arg)
    assert best>=0
certificate(40,50,100)
