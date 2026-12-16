# SPDX-License-Identifier: Apache-2.0
"""PC-849. Global finite-resolution Bloch nets for the random hopping spectrum.

Run python3 -I verify.py --self-test or python3 -I verify.py --example > in.json
then python3 -I verify.py in.json with Python 3.11+ standard library.
The certificate proves that EVERY point of Sigma, indeed the entire
numerical-range diamond common to all sign sequences as an outer bound,
has distance strictly less than epsilon to some periodic Bloch energy.
The period is bounded by the longest supplied word. A single such bound
does not imply the conjectured equality for arbitrarily small epsilon.

JSON up to 8 MB. Fields
  den         integer D in 1..10^45
  radius      integer R in 1..10^45, a common localization error R/D
  epsilon     pair [p,q], integers in 1..10^45, R/D < p/q < 1
  depth       maximum subdivision depth 0..18
  disks       nonempty list of [word,x,y], <=4096 entries
Each word is a string of 1 to 120 signs '+' or '-'. Each x,y is an
integer of absolute value <=10^45, yielding candidate center (x+iy)/D.
Work caps are sum of squared word lengths <= 400000 and 5 million
triangle-disk tests. Rejection may be inconclusive. The example was
generated with approximate polynomial roots and a greedy covering step.
No trust in that generation is needed.

Why the diamond. In the complex numerical range, adjacent sites contribute
conj(u_n) u_{n+1} + b_{n+1} conj(u_{n+1}) u_n, which is real or purely
imaginary. Its l1 norm in C is <=2 |u_n| |u_{n+1}|. Summation for unit u
gives |Re z| + |Im z| <= 2. Outside the diamond, distance to it bounds
||(H-z)u|| from below, and the conjugate estimate holds for the adjoint.
Hence the range is closed and dense, proving invertibility. It is enough
to cover the triangle with corners 0, 2 and 1+i because complex
conjugation preserves the Bloch condition and multiplication of a Bloch
sequence by i^n sends (b,z) to (-b,iz), with multiplier multiplied by i^m
over one period m. These symmetries and their inverses give all octants.

For the word b with m letters, multiply transfer matrices
[[z,-b_j],[1,0]] in recurrence order. A Bloch solution exists exactly
when a product eigenvalue has modulus one. With determinant d=prod b_j
and trace P(z), this is equivalent to P(z)=lambda+d/lambda for some
unit lambda, i.e. P(z) in [-2,2] if d=+1 or i[-2,2] if d=-1.
The selected target T is the projection of P(center) onto that segment.
Compute D^m (P((x+iy+R*t)/D)-T) as an exact polynomial in t with
Gaussian integer coefficients. On |t|=1 the largest component of the
linear coefficient bounds the linear modulus below. The sum of l1
norms of all other coefficients bounds the residual above. A strict
separation gives a zero inside by Rouche's theorem, hence a genuine
periodic energy in the disk, with no singular-value inference.
Indeed, truncating a nonzero Bloch wave to N periods gives a residual
of bounded norm at the cut ends and a norm proportional to sqrt(N).
Normalizing gives an approximate eigenvector sequence.

Starting with the triangle, recursively split unverified triangles into
four using all three edge midpoints. Acceptance requires each leaf's
three vertices to lie within epsilon-R/D of the SAME certified center.
By convexity the entire leaf lies there. Triangle inequalities give the
desired strict distance. All dyadic vertices and comparisons are exact.

https://github.com/OpenRSI-Foundation/physics-commons/issues/198
https://github.com/OpenRSI-Foundation/physics-commons/issues/325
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

Z=(0,0)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def times(c,a):return c*a[0],c*a[1]

def monodromy(word,x,y,r,D):
    # Scaled matrices [[x+iy+r*t, -sD],[D,0]]. Entries are polynomials.
    a,b,c,d=[(1,0)],[Z],[Z],[(1,0)]
    for s in word:
        k=-D if s=='+' else D
        def next_row(u,v):
            w=[Z]*(len(u)+1)
            for i,(e,f) in enumerate(u):
                w[i]=add(w[i],(x*e-y*f,x*f+y*e))
                w[i+1]=(r*e,r*f)
            for i,t in enumerate(v): w[i]=add(w[i],times(k,t))
            return w
        a,b,c,d=next_row(a,c),next_row(b,d),[times(D,t) for t in a],[times(D,t) for t in b]
    return [add(u,v) for u,v in zip(a,d+[Z])]

def disk(word,x,y,r,D):
    p=monodromy(word,x,y,r,D)
    k=word.count('-')%2
    h=2*D**len(word)
    target=max(-h,min(h,p[0][k]))
    p[0]=add(p[0],(0,-target) if k else (-target,0))
    lead=max(map(abs,p[1]))
    error=sum(abs(a)+abs(b) for j,(a,b) in enumerate(p) if j!=1)
    check(error<lead,'Rouche inequality')
    return Q(error,lead)

def verify(d):
    check(type(d) is dict and set(d)=={'den','radius','epsilon','depth','disks'},'fields')
    D=integer(d['den'],1)
    r=integer(d['radius'],1)
    eps=ratio(d['epsilon'])
    depth=integer(d['depth'],0,18)
    check(Q(r,D)<eps<1,'epsilon')
    disks=d['disks']
    check(type(disks) is list and 1<=len(disks)<=4096,'disk count')
    worst=cost=m=0
    h=1<<depth
    centers=[]
    for item in disks:
        check(type(item) is list and len(item)==3,'disk')
        word,x,y=item
        check(type(word) is str and 1<=len(word)<=120 and set(word)<=set('+-'),'period')
        x,y=integer(x),integer(y)
        cost+=len(word)**2
        check(cost<=400000,'word work cap')
        m=max(m,len(word))
        worst=max(worst,disk(word,x,y,r,D))
        centers.append((x*h,y*h))
    scale=D*h
    B=(eps*scale-r*h)**2
    bound=B.numerator//B.denominator
    work=leaves=used=0
    def mid(a,b):return (a[0]+b[0])//2,(a[1]+b[1])//2
    def tile(a,b,c,k):
        nonlocal work,leaves,used
        for x,y in centers:
            work+=1
            check(work<=5000000,'cover work cap')
            if all((u-x)**2+(v-y)**2<=bound for u,v in (a,b,c)):
                leaves+=1
                used=max(used,k)
                return
        check(k<depth,'uncovered triangle')
        u,v,w=mid(a,b),mid(b,c),mid(c,a)
        for sub in [(a,u,w),(b,v,u),(c,w,v),(u,v,w)]:tile(*sub,k+1)
    tile((0,0),(2*scale,0),(scale,scale),0)
    return dict(valid=True,strict_distance=str(eps),period_at_most=m,
                centers=len(centers),leaves=leaves,depth=used,tests=work,
                max_linear_error_ratio=str(worst))

EXAMPLE=dict(den=1000000,radius=2,epsilon=[1,5],depth=12,disks=[["+", 125000, 0],
    ["---+--+++", 397500, 52070],
    ["---------+", 239915, 174131],
    ["----+-++", 863392, 36676],
    ["--+++-++++", 622536, 35544],
    ["---++++", 748355, 169086],
    ["---+---+++", 502974, 412076],
    ["-+-+-++++", 627078, 283249],
    ["-----+--++", 373969, 295457],
    ["--+--+-+++", 504506, 82689],
    ["-++++++++", 1883949, 26361],
    ["-++++", 1622225, 42012],
    ["-+++++", 1755303, 85489],
    ["---++--+++", 1143622, 39799],
    ["----++-+++", 1371811, 46782],
    ["--++-+++++", 1230702, 182328],
    ["-++", 1322876, 500000],
    ["-++-+++", 1399232, 325640],
    ["-+++", 1529086, 257066],
    ["-++++", 1666148, 142387],
    ["--+++-++++", 1497623, 82936],
    ["--+-+++-++", 1364988, 198520],
    ["-+-+", 958415, 958415],
    ["-+-++", 1102785, 665457],
    ["-+-+-++", 1014899, 776218],
    ["-+-+-+++++", 880578, 802878],
    ["-+-++-++", 1169198, 557320],
    ["--+-+++-+", 634669, 542912],
    ["---++-+-++", 852444, 535533],
    ["-+-++++++", 747551, 665017],
    ["-+-++-+-++", 995932, 585868],
    ["---++--++", 999967, 83638],
    ["--+-++", 1132971, 190037],
    ["-++-+++", 873178, 201130],
    ["-++-++-+++", 1254415, 337433],
    ["-++++-++++", 762400, 329821],
    ["--+-++-+", 999403, 413966]])

def tests():
    x=EXAMPLE
    print(verify(x))
    y=dict(x,den=100,radius=1,epsilon=[7,10],
           disks=[['+',j,0] for j in range(0,201,20)]+
                 [['+-',j,j] for j in range(10,101,10)])
    print(verify(y))
    print(verify(dict(y,disks=y['disks']+[['-',0,180]])))
    # Independent trace test at z0=3+4i with variable section 2*t.
    # P_-(z)=z, P_+-(z)=z^2, P_-++(z)=z^3-z
    check(monodromy('-',3,4,2,1)==[(3,4),(2,0)],'trace1')
    check(monodromy('+-',3,4,2,1)==[(-7,24),(12,16),(4,0)],'trace2')
    check(monodromy('-++',3,4,2,1)==[(-120,40),(-44,144),(36,48),(8,0)],'trace3')
    for bad in (dict(y,depth=0),dict(y,disks=y['disks'][:11]),dict(y,epsilon=[1,3]),
                dict(y,disks=y['disks']+[['+',0,150]]),
                dict(y,disks=y['disks']+[['+',0,1]]),
                dict(y,disks=y['disks']+[['-',180,0]]),
                dict(y,disks=y['disks']+[['+-',0,0]]),dict(y,den=True),
                dict(y,radius=0),dict(y,disks=[['',0,0]]),dict(y,epsilon=[0,0]),
                dict(y,depth=19),dict(y,disks=[['-x',0,0]]),dict(y,target=0)):
        reject(bad)
    print('PASS 3 positives, 3 trace controls, 14 negatives')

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
