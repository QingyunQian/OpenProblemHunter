# SPDX-License-Identifier: Apache-2.0
"""PC-3071. Feedback transport with overlapping traffic resources.

Usage: Python 3.11+ standard library. Run python3 -I verify.py --self-test,
--example > input.json, or pass the path of a JSON input instead.

Model. A finite classical jump system retains the initial noisy measurement
label m, unchanged throughout the feedback stage. Include the conditional
entropy change in corrected dissipation (ordinary system entropy change
minus the change of mutual information with the label). Measurement and
memory reset are outside this stage. Each label can select arbitrary
time-dependent rates on the same simple graph. Assume bidirectional edges
when used, local detailed balance with controllable edge affinities, kB=1.
Traffic costs in each resource are nonnegative weighted sums of expected
jump counts, with weights allowed to depend on both label and edge.
Several resources can charge the same jump. Caps are speed times duration.
Joint initial masses p are strictly positive. Joint final masses q are
fixed for mode "diss", only vertex totals are fixed for mode "heat".
The latter minimizes dimensionless bath heat beta Q, positive into bath.

Proof. Write J for the integrated net current and C for integrated traffic
of a label-edge pair, measured in joint probability. The two directional
fluxes integrate to (C+-J)/2. Jensen or the log-sum inequality bounds
dissipation below by F=|J| log((C+|J|)/(C-|J|)) per pair. Zero pairs cost
zero and C=|J|>0 costs infinity. For strictly positive endpoints the
submitted upper certificate attains these costs: interpolate joint masses
linearly and divide constant directional fluxes (C+-J)/(2T) by the joint
mass at the origin. The checked flow balance gives the master equation.
Bath heat equals dissipation plus sum q log q minus sum p log p since
record probabilities are unchanged. No cross-label current cancellation
is made before costing.

Dual proof. For each submitted slope parameter 0<=r<1 define
 d=log((1+r)/(1-r))+2r/(1-r^2), u=2r^2/(1-r^2).
Convexity of v log((1+v)/(1-v)) (second derivative 4/(1-v^2)^2)
gives F>=d|J|-u C. Check that the absolute vertex potential difference
is at most d, and prices times resource weights sum to at least u.
Summing proves the universal bound phi.(q-p)-T(price.speed). In heat
mode alternative terminal masses b must also be covered. Tangency of
entropy gives sum b log b >= sum b log q for the positive candidate q
of total mass one, valid even at b=0. Minimize the terminal linear cost
with a transportation dual: add row offsets times fixed record masses
and, for each vertex, its target mass times min_m(phi+log q-offset).
This produces a lower bound I-T*P for EVERY duration. Consequently any
feedback protocol with cost <= ceiling requires T >= (I-ceiling)/P if
P>0. No strong-duality assumption is needed.

Arithmetic. Reduce log arguments to 2^k y, 1<=y<2. For z=(y-1)/(y+1)
the log series is 2 sum z^(2i+1)/(2i+1). The first omitted term divided
by 1-z^2 bounds the tail. Products and sums of log bounds are rounded
outward to a fixed decimal grid via integer division. All feasibility
and dual-sign tests use exact rationals.

Input format in --example, exact keys only. M=1..10 labels, N=2..32
vertices, E=1..80 oriented simple edges, R=1..16 resources. Matrices
p,q,phi are M x N. J,C,r are M x E. weights is R x M x E. speed and
price are R-vectors, offset is an M-vector (zero in diss mode). target
is an N-vector of output vertex totals. Vertices are indexed from 0.
bounds=[lower,upper] must enclose the optimum at T. ceiling and min_time
state a speed-limit claim, use min_time=0 to omit it. Integers or string
rationals p/q, 30 decimal digits per part. Files up to 262144 bytes.
"""
from fractions import Fraction as F
from functools import lru_cache
import json,sys,re

def need(c,m):
    if not c: raise ValueError(m)

def num(s):
    need(type(s) in (int,str) and re.fullmatch(r'-?[0-9]{1,30}(/[1-9][0-9]{0,29})?',str(s)),'rational')
    return F(s)

def sized(x,n,m=None):
    need(type(x)==list and n<=len(x)<=(n if m is None else m),'shape')
    return x

def vec(x,n):return list(map(num,sized(x,n)))
def mat(x,m,n):return [vec(v,n) for v in sized(x,m)]
def dots(a,b):return sum(u*v for u,v in zip(a,b))

GRID=10**36
def series(x):
    z=(x-1)/(x+1)
    need(0<=z<=F(1,3),'series')
    a=z
    s=F(0)
    for i in range(40):
        s+=2*a/(2*i+1)
        a*=z*z
    hi=s+2*a/(81*(1-z*z))
    return F(s*GRID//1,GRID),F(-(-hi*GRID//1),GRID)

TWO=series(F(2))

@lru_cache(maxsize=4096)
def log(x):
    need(x>0,'log')
    k=x.numerator.bit_length()-x.denominator.bit_length()
    y=x/F(2)**k
    if y<1:k-=1;y*=2
    a,b=series(y)
    return a+min(k*TWO[0],k*TWO[1]),b+max(k*TWO[0],k*TWO[1])

def verify(t):
    need(type(t)==dict and t.keys()==EX.keys(),'fields')
    mode=t['mode']
    need(mode in ('heat','diss'),'mode')
    T,ceiling,tmin=[num(t[k]) for k in ('T','ceiling','min_time')]
    lo,hi=vec(t['bounds'],2)
    need(0<T and 0<=tmin and lo<=hi,'domain')
    m=len(sized(t['p'],1,10)); n=len(sized(t['target'],2,32))
    e=len(sized(t['edges'],1,80)); h=len(sized(t['speed'],1,16))
    edges=sized(t['edges'],e);seen=set()
    for pair in edges:
        i,j=sized(pair,2)
        need(type(i)==type(j)==int and 0<=i<n and 0<=j<n and i!=j,'edge')
        seen.add((min(i,j),max(i,j)))
    need(len(seen)==e,'parallel')
    p,q,phi=[mat(t[k],m,n) for k in ('p','q','phi')]
    J,C,r=[mat(t[k],m,e) for k in ('J','C','r')]
    speed,price=[vec(t[k],h) for k in ('speed','price')]
    offset,target=vec(t['offset'],m),vec(t['target'],n)
    weights=[mat(o,m,e) for o in sized(t['weights'],h)]
    need(min(speed)>0 and min(price)>=0 and all(min(row)>=0 for w in weights for row in w),'resource sign')
    need(sum(map(sum,p))==1 and all(min(a)>0 for a in p+q),'probabilities')
    need([sum(col) for col in zip(*q)]==target,'terminal')
    P=dots(speed,price)
    for w,v in zip(weights,speed):
        need(sum(dots(a,b) for a,b in zip(w,C))<=T*v,'traffic cap')
    upper=F(0)
    I=-sum(dots(a,b) for a,b in zip(p,phi))
    for k in range(m):
        balance=p[k].copy()
        for l,(i,j) in enumerate(edges):
            flow=J[k][l]
            a,c,z=abs(flow),C[k][l],r[k][l]
            balance[i]-=flow
            balance[j]+=flow
            need(c>a or a==c==0,'capacity')
            if a:upper+=a*log((c+a)/(c-a))[1]
            need(0<=z<1,'slope')
            d=log((1+z)/(1-z))[0]+2*z/(1-z*z)
            need(abs(phi[k][j]-phi[k][i])<=d,'dual drop')
            need(sum(v*w[k][l] for v,w in zip(price,weights))>=2*z*z/(1-z*z),'dual price')
        need(balance==q[k],'balance')
    if mode=='heat':
        upper+=sum(x*log(x)[1] for a in q for x in a)
        upper-=sum(x*log(x)[0] for a in p for x in a)
        I-=sum(x*log(x)[1] for a in p for x in a)
        I+=dots(offset,map(sum,p))
        for j in range(n):
            I+=target[j]*min(phi[k][j]+log(q[k][j])[0]-offset[k] for k in range(m))
    else:
        need(not any(offset),'offset')
        I+=sum(dots(a,b) for a,b in zip(q,phi))
    lower=I-T*P
    need(lo<=lower<=upper<=hi,'optimum bracket')
    if tmin:need(P>0 and tmin*P<=I-ceiling,'time claim')
    a=10**18
    return dict(valid=True,mode=mode,lower=str(F(lower*a//1,a)),upper=str(F(-(-upper*a//1),a)),
                speed_lower=str(tmin),records=m,edges=e)

def S(x):return str(x)
def diamond():
    b=F(1915308947761335,10**18)
    a=F(1,4)-b
    j=F(1,1024)
    d=F(2431945622001443,10**15)
    q=[S(a),'1/8','1/8',S(b)]
    p=[S(a+j),'1/8','1/8',S(b-j)]
    f=[S(d*k) for k in (0,1,1,2)]
    y=[j/3,j/3,2*j/3,2*j/3,0]
    return dict(mode='heat',edges=[[0,1],[1,3],[0,2],[2,3],[1,2]],
      T=1,p=[p,p[::-1]],q=[q,q[::-1]],target=['1/4']*4,
      phi=[f,f[::-1]],J=[list(map(S,y)),[S(-v) for v in y]],
      C=[[S(2*v) for v in y]]*2,r=[['1/2']*4+[0]]*2,
      weights=[[[1,2,1,2,1]]*2,[[2,1,2,1,2]]*2],speed=['3/256']*2,
      price=['2/9']*2,offset=[0,0],ceiling='-5826478291/1000000000000',
      min_time='999999999/1000000000',bounds=['-5826478292/1000000000000','-5826478291/1000000000000'])

EX=diamond()

def unique(p):
    need(len(dict(p))==len(p),'duplicate')
    return dict(p)

def load(x):
    need(len(x)<=262144,'length')
    return json.loads(x,object_pairs_hook=unique)

def selftest():
    print(verify(EX))
    W=[[[1,2,1,2,1],[2,1,2,1,2]], [[2,1,2,1,2],[1,2,1,2,1]]]
    shifted=[[S(F(t)+k) for t in row] for k,row in enumerate(EX['phi'])]
    print(verify(dict(EX,phi=shifted,offset=[0,1],weights=W)))
    d=dict(EX,mode='diss',bounds=['4291454252/1000000000000','4291454253/1000000000000'],
           ceiling='4291454253/1000000000000')
    print(verify(d))
    t=dict(mode='diss',edges=[[0,1]],p=[['3/4','1/4']],q=[['1/4','3/4']],
           target=['1/4','3/4'],J=[['1/2']],C=[[1]],T=1,
           phi=[[0,EX['phi'][0][1]]],r=[['1/2']],price=['2/3'],
           speed=[1],weights=[[[1]]],offset=[0],bounds=['54930614/100000000','54930615/100000000'],ceiling=0,min_time=1)
    print(verify(t))
    print(verify(dict(t,mode='heat')))
    u=dict(t,p=t['q'],J=[[0]],C=[[0]],r=[[0]],phi=[[0,0]],price=[0],bounds=[0,0],min_time=0)
    print(verify(u))
    need(log(F(1))==(0,0),'unit')
    for v in range(2,35):
        a,b=log(F(v))
        l,h=log(F(1,v))
        need(a+l<=0<=b+h and b-a<F(1,10**32),'reciprocals')
    forfeit=dict(EX,price=[0,'2/9'])
    bad=[forfeit,dict(EX,price=['-1/2',1]),dict(EX,target=[1,0,0,0]),
        dict(EX,mode='diss'),dict(EX,min_time=1),dict(EX,speed=['1/100','3/256']),
        dict(t,C=[['1/2']]),dict(t,J=[['-1/2']]),dict(t,r=[[1]]),
        dict(t,phi=[[0,'2431945622001444/1000000000000000']]),
        dict(t,p=[[True,0]]),dict(t,weights=[[[-1]]]),dict(t,q=[[0,1]]),
        dict(t,bounds=['11/20',1]),dict(t,bounds=[0,'1/2'])]
    for v in bad:
        try: verify(v)
        except ValueError as e:print('reject',e)
        else: raise RuntimeError('false acceptance')
    for raw in [b'{"T":1,"T":2}',b' '*262145]:
        try:load(raw)
        except ValueError:continue
        raise RuntimeError('format')
    print('PASS six positives, 33 reciprocal checks and',len(bad)+2,'rejections')

if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'usage')
        f=sys.argv[1]
        if f=='--self-test':selftest()
        elif f=='--example': print(json.dumps(EX))
        else:
            with open(f,'rb') as src:print(json.dumps(verify(load(src.read(262145)))))
    except (ValueError,TypeError,ArithmeticError,OSError,RecursionError) as e:
        print(json.dumps(dict(valid=False,reason=str(e)[:100])))
        sys.exit(1)
