"""Exact lift check. The BFS uses no formula for the shortest relation."""
from math import gcd
from collections import deque

def test(b,what):
    if not b: raise ValueError(what)

def dist(L,a,b):
    seen={(0,0)}
    Q=deque([(0,0,0)])
    while Q:
        x,P,w=Q.popleft()
        if x==0 and P: return w
        for t,i in ((a,1),(-a,1),(b,2),(-b,2)):
            y=((x+t)%L,P^i)
            if y not in seen:
                seen.add(y)
                Q.append((*y,w+1))
    raise ValueError("no returning walk")

def verify(r,L):
    D=2*r-1
    t=r*(r-1)
    u=-r*r
    test(L%2 and gcd(D,L)==1 and L>r*r,'ring')
    def move(s,k): return {(x+k)%L for x in s}
    def diff(s,k): return s ^ move(s,k)
    def make(points):
        v=set()
        for i in points: v.symmetric_difference_update([i%L])
        return v
    # indexes (first seed row, second seed row, edge type, cyclic position)
    S=make(i*t+j*D for i in range(r) for j in range(r))
    f=make([i*t+r*D for i in range(r-1)] +
           [(r-1)*t+r*D+j*u for j in range(r)])
    vL,vR=diff(S,D),diff(S,t)
    test(diff(f,u)==vL and diff(vL,t)==diff(vR,D),'polynomial identities')
    # Lift directly to positions of the full merged X-check matrix.
    data={(i,0,0,x) for i in (1,2) for x in f}
    aux={(0,0,0,x) for x in vL}|{(0,0,1,x) for x in vR}
    synd=set()
    for h,E in enumerate((data,aux)):
        for i,j,e,x in E:
            step=D if e else (t,u,u)[i]
            synd.symmetric_difference_update([(h,i,j,x),(h,i,j,(x+step)%L)])
            if h==1 and i==0 and e==0:
                synd.symmetric_difference_update([(0,k,j,x) for k in (1,2)])
    test(not synd,"merged syndrome")
    test(sum(i==1 and j==0 and e==0 for i,j,e,x in data)%2,"surviving X")
    d1,d2=dist(L,t,D),dist(L,u,D)
    d=min(d1,d2)
    wt=len(data)+len(aux)
    test(wt<d,"strict decrease")
    print('r',r,'L',L,'n',18*L,'sector distances',d1,d2,
          'data',len(data),'aux',len(aux),'merged upper',wt,'syndrome 0, survivor parity 1')

if __name__=='__main__':
    for r,L in ((7,3001),(8,5003),(10,10007),(12,22001)):
        verify(r,L)
