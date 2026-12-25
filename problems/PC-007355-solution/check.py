# SPDX-License-Identifier: Apache-2.0
from itertools import product, combinations
from collections import Counter

def slab(p,normal):
    return tuple(product(*(range(i,i+1+(j!=normal)) for j,i in enumerate(p))))

def tiling(t):
    cap=[slab((x,-2,z),2) for x in (0,2) for z in (0,1,2)]
    return cap+[slab((t,0,0),2),slab((1-t,0,2),2),
                slab((2-2*t,0,0),0),slab((2*t,0,1),0)]

def tilt(s,a=2):
    q=[]
    for p in s:
        x,y,z=p[(a+1)%3],p[(a+2)%3],p[a]
        if (x+y)%2==0:
            q.append(((x+y)//2,(y-x)//2,z))
    assert len(q)==2
    return tuple(sorted(q))

def completion():
    # Write (u,v) followed by the lower height of a vertical domino.
    lower=[(-1,-2,0),(-1,-2,2),(-1,0,1),(-1,1,2)]
    d=[((u,v,z),(u,v,z+1)) for u,v,z in lower]
    # Each entry gives the two end columns at the indicated height.
    for z,pairs in [
        (0,[((-1,0),(-1,1)),((0,1),(1,1))]),
        (1,[((-1,1),(0,1)),((1,0),(1,1))]),
        (2,[((0,1),(1,1))]),
        (3,[((-1,-1),(-1,0))]+[((0,v),(1,v)) for v in range(-2,2)])]:
        d.extend([(a+(z,),b+(z,)) for a,b in pairs])
    return d

def cover(pieces,region):
    flat=[p for s in pieces for p in s]
    assert len(flat)==len(region) and set(flat)==region

def twist(doms,a=2,detail=False):
    # White is even. Reversing all arrows has no effect.
    horizontal=[]
    for p,q in doms:
        assert sum(abs(i-j) for i,j in zip(p,q))==1
        if p[a]!=q[a]: continue
        i,j=(a+1)%3,(a+2)%3
        flat={(p[i],p[j]),(q[i],q[j])}
        s=1-2*(sum(p)%2)
        horizontal.append((p[a],flat,s*(q[i]-p[i]),s*(q[j]-p[j])))
    score=Counter()
    for z,A,x,y in horizontal:
        for h,B,X,Y in horizontal:
            if h>z and A&B:score[z,h]+=X*y-Y*x
    if detail:print('fourfold contributions',sorted(score.items()))
    assert sum(score.values())%4==0
    return sum(score.values())//4

def witness():
    R=set(product(range(4),[-2,-1],range(3))) | {
        (x,y,z) for x,y,z in product(range(3),range(2),range(3)) if (x,z)!=(1,1)}
    base={(0,-2),(1,-2),(-1,-1),(0,-1),(1,-1),(0,0),(1,0)}
    U={(u,v,z) for u,v in base for z in range(3)}-{(1,0,1)}
    B=set(product(range(-1,2),range(-2,2),range(4)))
    C=completion()
    assert (len(R),len(U),len(B),len(C))==(40,20,48,14)
    cover(C,B-U)
    for t in (0,1):
        T=tiling(t)
        cover(T,R)
        d=[tilt(s) for s in T]
        cover(d,U)
        cover(d+C,B)
        w=[twist(d+C,a,a==2) for a in range(3)]
        assert w==[t]*3
        print('tiling',t,'completed twists',w)
    # Fibers for the contractions in the argument.
    assert all((x,-1,z) in R for x,y,z in R)
    assert all((0,v,z) in U for u,v,z in U)
    assert all((0,v,z) in U for v,z in product(range(-2,1),range(3)))

def local():
    def mask(i,j):
        return {(x,y):((x-i)*y+(y-j)*(x+1))%2
                for x in [i,i+1] for y in [j,j+1]}
    patterns=[mask(*p) for p in product(range(4),repeat=2)]
    for a in patterns: assert sum(a.values())%2==0
    for a,b in combinations(patterns,2):
        assert sum(a[x,y]+b[x,y]+int((x+y)%2==0) for x,y in a.keys() & b.keys())%2==0
    print('commutation tests passed')

def boxes(size):
    ps=list(product(*(range(n) for n in size)))
    moves={p:[s for i in range(3) if set(s:=slab(p,i))<=set(ps)] for p in ps}
    def rec(rem,t):
        if not rem:
            yield t
            return
        for s in moves[min(rem)]:
            if all(p in rem for p in s):
                yield from rec(rem.difference(s),t+[s])
    count=0
    for t in rec(set(ps),[]):
        for a in range(3):
            assert twist([tilt(s,a) for s in t])%2==0
        count+=1
    assert count>0
    print('box',size,'all',count,'tilings even on all axes')

if __name__=="__main__":
    witness()
    local()
    for side in [(2,2,2),(2,3,4),(3,4,4),(4,4,4),(4,4,5)]:
        boxes(side)
