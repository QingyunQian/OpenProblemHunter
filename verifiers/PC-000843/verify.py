# SPDX-License-Identifier: Apache-2.0
"""PC-843 | Rigorous upper certificates from local obstacle automata.

Python 3.11+ standard library. Run python3 -I verify.py --self-test or
python3 -I verify.py --example > in.json and python3 -I verify.py in.json.
The default example certifies mu <= 2699/1000 independently of published
bounds. It does not improve the benchmark. To claim a resolution set
strict=true, which requires the upper bound strictly below 53/20.

Certificate JSON (8 MB). All fields mandatory. Choose a finite stencil
by giving one representative [a,b], 0<=b<=a<=9 per orbit of the signed
permutation group on the square lattice, sorted with no repeats, in
'orbits'. Include [0,0] and [1,0]. Limit 96 sites. 'upper' is [p,q]
with integers 1<=p,q<=10^45 and 1<p/q<3. 'strict' is boolean.
'rounds' is in 0..250. 'potential' is null for automatic powers or
a list of positive integer seeds <=10^45, one for each reachable state
in BFS order starting at zero, neighbors E,N,W,S. 'strict' and 'upper'
are always checked. Limit 450,000 states and 25,000,000 state-rounds.
The program reports the worst edge-sum ratio exactly. Aggregating
symmetry-equivalent states never drops transition multiplicities.

Construction and proof. At the origin (current endpoint), mark a subset
of the genuinely visited sites, not including the endpoint. A step
cannot hit a mark. Translate the marks and previous endpoint into the
new frame, dropping everything outside the stencil. In a relaxation
where only the marks are forbidden, flood from the new endpoint. If its
component cannot reach a stencil site with a neighbor outside, discard
the transition. Any continuation then stays on fewer than |stencil|+1
sites, since genuine self-avoidance only removes possibilities.
Otherwise keep marks on the rim or adjacent to that component. This
second deletion only forgets some obstacles. Transport by a signed
permutation choosing the minimum integer mask. By induction the marks
are still occupied in that frame. Every admissible step has a unique
direction in the current frame. Distinct directions are distinct edges,
even at symmetric states. Fix any deterministic tie convention among
equal minima. One recovers a prefix from its directed edge sequence.

Write M for the resulting nonnegative adjacency with multiplicities,
s=|stencil|, o the empty state. For n>=s every SAW of length n has a
retained prefix of length n-s. The remaining tail has at most 4^s
choices, so c_n <= 4^s (M^(n-s) 1)[o]. Given any seed y>=1, let
x=M^rounds y, computed in integers. The check Mx<=r x implies
c_n <= 4^s r^(n-s-rounds) x[o] whenever n>=s+rounds. This works even
if dead states have zero potential after powering. We explicitly test
their inequalities too. Taking nth roots proves mu <= r. The method
does not invoke the equality of bridge and walk growth constants.

Proposal https://github.com/OpenRSI-Foundation/physics-commons/issues/97
"""
import json, sys
from fractions import Fraction as Q

def check(ok,msg):
    if not ok: raise ValueError(msg)

def unique(pairs):
    result=dict(pairs)
    check(len(pairs)==len(result),'duplicate field')
    return result

def integer(x,lo=-10**45,hi=10**45):
    check(type(x) is int and lo<=x<=hi,'integer')
    return x

def vector(x,n):
    check(type(x) is list and len(x)==n,'vector length')
    return tuple(integer(t) for t in x)

def ratio(x):
    p,q=vector(x,2)
    check(q>0,'denominator')
    return Q(p,q)

def reject(x,reason=None):
    try: verify(x)
    except ValueError as e:
        if reason: check(str(e)==reason,'rejected for wrong reason: '+str(e))
        print('reject',str(e))
    else: raise RuntimeError('false acceptance')

from itertools import product

def graph(orbits):
    check(type(orbits) is list and 2<=len(orbits)<=49,'stencil size')
    reps=[vector(x,2) for x in orbits]
    check(all(0<=y<=x<=9 for x,y in reps) and reps==sorted(set(reps)) and
          reps[:2]==[(0,0),(1,0)],'stencil')
    rotations=list(product((-1,1),(-1,1),(False,True)))
    def group(x,y):
        for a,b,c in rotations:
            yield (a*y,b*x) if c else (a*x,b*y)
    cells={z for x,y in reps for z in group(x,y)}
    check(len(cells)<=96,'stencil size')
    # Border padding stops all wraparound. Increasing x is to the east.
    width=2*reps[-1][0]+3
    def bit(x,y): return 1 << (width*width//2+x+width*y)
    vacant=bit(0,0)
    region=sum(bit(*z) for z in cells)
    def shift(x,k):return x<<k if k>0 else x>>-k
    shifts=[1,width,-1,-width]
    rim=region
    inside=region
    for h in shifts:inside &= shift(region,h)
    rim ^= inside
    image=[None]*(width*width)
    for z in cells:
        image[bit(*z).bit_length()-1]=tuple(bit(*v) for v in group(*z))
    def canon(m):
        # Transform one occupied site at a time in each of the eight frames.
        a=b=c=d=e=f=g=h=0
        while m:
            i=m.bit_length()-1
            u,v,w,x,y,z,r,s=image[i]
            a|=u; b|=v; c|=w; d|=x; e|=y; f|=z; g|=r; h|=s
            m^=1<<i
        return min(a,b,c,d,e,f,g,h)
    def step(m,h):
        if m & shift(vacant,h): return None
        obstacles=shift(m|vacant,-h)&region
        here=vacant
        free=region^obstacles
        while True:
            around=(here<<width)|(here>>width)|(here<<1)|(here>>1)
            new=here|(around&free)
            if new==here: break
            here=new
        if not here&rim:return None
        return canon(obstacles&(rim|around))
    states=[0]
    index={0:0}
    edges=[]
    for m in states:
        row=[]
        for h in shifts:
            b=step(m,h)
            if b is None: continue
            if b not in index:
                check(len(states)<450000,'state cap')
                index[b]=len(states)
                states.append(b)
            row.append(index[b])
        edges.append(tuple(row))
    return edges,len(cells)

def mul(g,p): return [sum(p[j] for j in row) for row in g]

def verify(d):
    check(type(d) is dict and set(d)=={'orbits','upper','rounds','potential','strict'},'fields')
    check(type(d['strict']) is bool,'mode')
    t=integer(d['rounds'],0,250)
    r=ratio(d['upper'])
    check(1<r<3,'range')
    check(not d['strict'] or r<Q(53,20),'strict target')
    edges,s=graph(d['orbits'])
    n=len(edges)
    check(n*(t+1)<=25000000,'work')
    x=d['potential']
    if x is None:x=[1]*n
    check(type(x) is list and len(x)==n,'potential length')
    for a in x:integer(a,1)
    for _ in range(t): x=mul(edges,x)
    y=mul(edges,x)
    check(x[0]>0,'root')
    p,q=r.numerator,r.denominator
    a,b=0,1
    for u,v in zip(y,x):
        check(q*u<=p*v,'potential inequality')
        if u*b>a*v:a,b=u,v
    return dict(valid=True,mu_upper=str(r),strict_target=r<Q(53,20),states=n,
                stencil_size=s,edges=sum(map(len,edges)),ratio_max=str(Q(a,b)),
                exponent_offset=s+t,x_root=x[0])

def diamond(r):return [[x,y] for x in range(r+1) for y in range(x+1) if x+y<=r]

EXAMPLE=dict(orbits=sorted(diamond(5)+[[3,3]]),upper=[2699,1000],strict=False,
             potential=None,rounds=50)
def tests():
    x=EXAMPLE
    y=dict(x,orbits=diamond(3),rounds=30,upper=[2753,1000])
    z=dict(x,orbits=diamond(4),rounds=26,upper=[2722,1000])
    for w,num in [(x,28986),(y,38),(z,453)]:
        out=verify(w)
        print(out)
        check(out['states']==num,'orbit count')
    edges,s=graph(y['orbits'])
    p=[1]*len(edges)
    for count in [1,4,12,36,100,284,780]:
        check(p[0]==count,'short walk regression')
        p=mul(edges,p)
    print('short walk counts pass')
    out=verify(dict(y,potential=[2]*38))
    check(out['ratio_max']==verify(y)['ratio_max'],'seed scaling')
    for z in (dict(y,rounds=0),dict(y,potential=[1]*37),dict(y,upper=[53,20]),
              dict(y,potential=[1]*37+[0]),dict(y,rounds=True),
              dict(y,strict=True,upper=[53,20]),dict(y,strict=True,upper=[2649,1000]),
              dict(y,upper=[3,0]),dict(y,orbits=[[0,0],[1,1]]),
              dict(y,orbits=[[0,0],[1,0],[1,0]]),dict(y,strict=0),
              dict(y,orbits=[[0,0],[1,0],[1,2]]),dict(y,edges=[])): reject(z)
    print('PASS 4 positives, 13 rejections')

if __name__=='__main__':
    try:
        check(len(sys.argv)==2,'expected --self-test, --example or a certificate path')
        arg=sys.argv[1]
        if arg=='--self-test': tests()
        elif arg=='--example': print(json.dumps(EXAMPLE))
        else:
            with open(arg,'rb') as f: data=f.read(8000001)
            check(len(data)<=8000000,'file size')
            print(json.dumps(verify(json.loads(data.decode('utf8'),object_pairs_hook=unique))))
    except Exception as e:
        print(json.dumps(dict(valid=False,reason=str(e)[:200])))
        sys.exit(1)
