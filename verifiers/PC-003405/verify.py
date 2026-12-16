# SPDX-License-Identifier: Apache-2.0
"""PC-3405. Homodyne-model identifiability and a short physical probe certificate.

Python 3.11+, standard library. Run python3 -I verify.py --self-test,
--example > pair.json or supply a path to pair.json. Input format below.

For each control j define L(X)=-i[H,X]+sum_B (B X B* - {B*B,X}/2)
over monitored and lost jumps. A monitored jump C_a has homodyne letter
G_a(X)=C_a X + X C_a*. Innovations have identity covariance. Compare
two finite-dimensional models possibly of different dimensions with a
common control and observation alphabet. Give L cost 2, G cost 1.

The linear unnormalized-state equation under reference Wiener records
is dX=L_j(X)dt+sum G_{ja}(X)dY_a. Its trace is the likelihood: taking
traces gives dT=T sum tr G_{ja}(X/T)dY_a. Positivity follows, for example,
by solving dV=(-iH-sum B*B/2)Vdt+sum C_a VdY_a and adding unobserved
terms by positive variation of constants in V^{-1}X V^{-*}. V is an
invertible stochastic exponential. Bounded drifts on normalized states
make the likelihood a true martingale on every finite interval. Tilting
by it gives the physical record law and usual normalized filter by Ito.

Use paired block letters. Pop product states by nondecreasing word cost.
Extend only vectors independent of previously retained ones. A discarded
vector and any common continuation are combinations of words of no
larger cost. Induction, or right-multiplying the first discarded prefix
by its suffix, proves completeness. The first unequal trace has minimum
weighted cost r. On exhaustion the retained span is invariant and all
traces agree. Hence the linear pair stays in that span for every common
predictable record policy, proving indistinguishability even with feedback.

A constructive quantitative check for the opposite branch
----------------------------------------------------------
Let c be the unequal trace difference, m the word length. Use slots of
duration h^2. At L letters take the contrast between waiting under the
specified control and omitting the slot. At G_a letters weight by
exp(1/2) sin(delta Y_a/h). The respective averaged maps are

 exp(h^2 L) - I ,
 [exp(h^2 L + i h G_a)-exp(h^2 L - i h G_a)]/(2i).

The latter identity follows from Ito on exp(+-i Y_a/h) X, using the
Gaussian correction to cancel the scalar drift. The i here complexifies
the real linear maps. The product has leading trace difference c h^r
and all further terms have degree >=r+2, by parity. The code uses the
induced 1-norm on real and imaginary matrix entries, extended to the
complexified coordinate space. If h0(max ||L||+max ||G||) <= 1/2 and
h0<=1, the sum of coefficient norms weighted by h0^degree for each slot
is at most exp(1/2)-1 < 1, since constant terms cancel. For both states
together let D be their combined entry norm. The remaining absolute error
is at most D(h/h0)^(r+2). Test it against |c|h^r/2, using dyadic h.

Expanding omitted slots gives a signed sum over schedules. Since each
sine weight is bounded by exp(1/2)<2 and the signed sum has 2^(#L)
terms, the maximum record TV over those schedules is at least
|c| h^r / 2^(m+2), for EVERY 0<h<=h_max, using time <=m h^2. Thus the
witness is operational. One can also toss independent fair inclusion
coins at L letters and retain the choices. The same bound holds for
the joint record-and-coin laws by testing the corresponding signed product.
TV is half the L1 distance. This conservative lower bound makes no
optimum-constant, stabilization or parameter-consistency claim.

Input keys as in --example. Each model gives a square factor R for the
initial state R R*/tr(R R*) and a list of 1..4 control settings. Every
setting includes Hermitian H, 1..3 monitored jumps and 0..4 lost jumps.
Entries are integers or [real,imag] integer pairs bounded by 100000 in
absolute value per part. H and all jumps are divided by scale (1..10^5).
Dimension 1..5. All controls and both models share the observed channel
count. 'cost' is the asserted minimum, or null for indistinguishable.
'controls' lists the 0-based permitted menu entries, allowing explicit
checks of information lost by restricting the policy. Files <=65536 bytes.
"""
from fractions import Fraction as F
from math import gcd
import json,sys,heapq

def need(t,m):
    if not t: raise ValueError(m)

def aslist(x,l,h):
    need(type(x)==list and l<=len(x)<=h,'array size')
    return x

def integer(x):
    need(type(x)==int and abs(x)<=100000,'entry')
    return x

def entry(x):
    if type(x)==int: return (integer(x),0)
    return tuple(map(integer,aslist(x,2,2)))

def plus(z,w):return (z[0]+w[0],z[1]+w[1])
def scale(k,z):return (k*z[0],k*z[1])
def adj(z):return (z[0],-z[1])
def mul(z,w):return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]
def dagger(A):return [[adj(t) for t in row] for row in zip(*A)]
def add(A,B):return [[plus(x,y) for x,y in zip(a,b)] for a,b in zip(A,B)]
def scalar(k,A):return [[mul(k,x) for x in a] for a in A]

def prod(A,B):
    def dot(a,b):
        v=(0,0)
        for x,y in zip(a,b): v=plus(v,mul(x,y))
        return v
    return [[dot(a,b) for b in zip(*B)] for a in A]

def flatten(A):return tuple(t for row in A for x in row for t in x)
def trace(X,d):return sum(X[i*2*(d+1)] for i in range(d))

def columns(d,H,M,J,k):
    # Integer matrices for 2 k^2 L and k G.
    K=scalar((0,-2*k),H)
    for B in M+J:
        K=add(K,scalar((-1,0),prod(dagger(B),B)))
    maps=[[] for _ in range(1+len(M))]
    for i in range(2*d*d):
        X=[[(0,0)]*d for _ in range(d)]
        X[i//(2*d)][i//2%d]=((1,0),(0,1))[i%2]
        def linear(A):return add(prod(A,X),prod(X,dagger(A)))
        Y=linear(K)
        for B in M+J:
            Y=add(Y,scalar((2,0),prod(prod(B,X),dagger(B))))
        maps[0].append(flatten(Y))
        for dst,C in zip(maps[1:],M):dst.append(flatten(linear(C)))
    return maps

def model(a,k):
    need(type(a)==dict and a.keys()=={'R','menu'},'model')
    d=len(aslist(a['R'],1,5))
    def mat(A):
        return [[entry(x) for x in aslist(row,d,d)] for row in aslist(A,d,d)]
    R=mat(a['R'])
    X=flatten(prod(R,dagger(R)))
    need(trace(X,d)>0,'zero preparation')
    menu=[]
    for u in aslist(a['menu'],1,4):
        need(type(u)==dict and u.keys()=={'H','record','lost'},'control')
        H=mat(u['H'])
        need(dagger(H)==H,'Hamiltonian')
        M=list(map(mat,aslist(u['record'],1,3)))
        J=list(map(mat,aslist(u['lost'],0,4)))
        menu.append(columns(d,H,M,J,k))
    return d,X,menu

def act(A,x):
    y=[0]*len(x)
    for col,c in zip(A,x):
        if c:
            for i,t in enumerate(col):y[i]+=c*t
    return tuple(y)

def extend(span,x):
    while any(x):
        i=next(i for i,v in enumerate(x) if v)
        g=gcd(*x)
        x=tuple(v//g for v in x)
        if i not in span:
            span[i]=x
            return True
        b=span[i]
        x=tuple(v*b[i]-w*x[i] for v,w in zip(x,b))
    return False

def verify(obj):
    need(type(obj)==dict and obj.keys()=={'scale','models','controls','cost'},'fields')
    k=integer(obj['scale'])
    need(k>0,'scale')
    a,b=[model(o,k) for o in aslist(obj['models'],2,2)]
    d,x,U=a
    e,y,V=b
    need(len(U)==len(V) and len({len(u) for u in U+V})==1,'menu mismatch')
    js=list(map(integer,aslist(obj['controls'],1,len(U))))
    need(len(set(js))==len(js) and all(0<=j<len(U) for j in js),'controls')
    claim=obj['cost']
    need(claim is None or type(claim)==int and 0<claim<=200,'cost')
    norm=[F(0)]*3
    abc=[]
    for j in js:
        for l,(P,Q) in enumerate(zip(U[j],V[j])):
            w,t=(1,k) if l else (2,2*k*k)
            norm[w]=max(norm[w],F(max(sum(map(abs,v)) for v in P+Q),t))
            abc.append((f'{j}:G{l-1}' if l else f'{j}:L',w,t,P,Q))
    h0=1/max(F(1),2*(norm[1]+norm[2]))
    D=F(sum(map(abs,x)),trace(x,d))+F(sum(map(abs,y)),trace(y,e))
    c0=trace(x,d)*trace(y,e)
    X=tuple(v*trace(y,e) for v in x)
    Y=tuple(v*trace(x,d) for v in y)
    queue=[(0,(),c0,X,Y)]
    span={}
    while queue:
        r,word,den,X,Y=heapq.heappop(queue)
        c=F(trace(X,d)-trace(Y,e),den)
        if c:
            need(r==claim,'incorrect minimum or false equivalence')
            h=F(1)
            while h>h0 or 2*D*h*h>abs(c)*h0**(r+2): h/=2
            return dict(valid=True,cost=r,word=word,coefficient=str(c),
                        h_max=str(h),tv_prefactor=str(abs(c)/2**(len(word)+2)),
                        independent_before=len(span))
        if extend(span,X+Y):
            for letter,w,t,P,Q in abc:
                heapq.heappush(queue,(r+w,word+(letter,),den*t,act(P,X),act(Q,Y)))
    need(claim is None,'indistinguishable')
    return dict(valid=True,cost=None,invariant_dimension=len(span))

def switched(strength):
    def matrix(entries):
        return [[entries.get((i,j),0) for j in range(4)] for i in range(4)]
    def ctrl(bonds):
        return dict(H=matrix({key:1 for i,j in bonds for key in [(i,j),(j,i)]}),
                    record=[matrix({(3,3):strength})],lost=[])
    return dict(R=matrix({(0,0):1}),menu=[ctrl([(0,1),(2,3)]),ctrl([(1,2)])])

EX=dict(scale=1,models=[switched(1),switched(2)],controls=[0,1],cost=13)

def unique(p):
    need(len(dict(p))==len(p),'repeated key')
    return dict(p)

def parse(data):
    need(len(data)<=65536,'length')
    return json.loads(data,object_pairs_hook=unique)

def qubit(z):
    return dict(R=[[1,0],[0,0]],menu=[dict(H=[[0,0],[0,0]],
              record=[[[1,0],[0,0]],[[0,0],[0,z]]],lost=[[[0,0],[1,0]]])])

def selftest():
    v=verify(EX)
    print(v)
    for j in [0,1]:print(verify(dict(EX,cost=None,controls=[j])))
    dec=dict(scale=2,models=[qubit(1),qubit(3)],cost=3,controls=[0])
    a=verify(dec)
    need(a['coefficient']=='-1/2','lost jump test')
    print(a)
    phase=qubit(1)
    phase['menu'][0]['record'][1]=[[0,0],[0,[1,2]]]
    t=verify(dict(dec,models=[qubit(1),phase],cost=None))
    print(t)
    u=qubit(1)
    u['R']=[[0,0],[0,1]]
    print(verify(dict(dec,models=[u,qubit(1)],cost=1)))
    bad=[dict(EX,cost=i) for i in (11,12,14,None,True)]+[dict(EX,controls=[0]),
        dict(EX,controls=[0,0]),dict(EX,scale=0),dict(dec,models=[qubit(1),switched(1)])]
    for var in ('H','M','J','R'):
        v=qubit(1)
        j=v['menu'][0]
        if var=='H':j['H'][0][0]=[0,1]
        if var=='M':j['record'].pop()
        if var=='J':j['lost'][0][0][0]=True
        if var=='R':v['R']=[[0,0],[0,0]]
        bad.append(dict(dec,models=[qubit(3),v]))
    for a in bad:
        try:verify(a)
        except ValueError as exc: print('reject',exc)
        else:raise RuntimeError('false acceptance')
    for raw in [b'{"R":1,"R":2}',b' '*65537]:
        try:parse(raw)
        except ValueError:continue
        raise RuntimeError('input')
    print('PASS 6 positives and',len(bad)+2,'rejections')

if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'usage')
        file=sys.argv[1]
        if file=='--self-test':selftest()
        elif file=='--example': print(json.dumps(EX))
        else:
            with open(file,'rb') as f:print(json.dumps(verify(parse(f.read(65537)))))
    except (ValueError,ArithmeticError,OSError,TypeError,RecursionError) as err:
        print(json.dumps(dict(valid=False,reason=str(err)[:100])))
        sys.exit(1)
