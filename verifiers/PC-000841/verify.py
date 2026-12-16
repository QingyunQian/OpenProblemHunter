# SPDX-License-Identifier: Apache-2.0
"""PC-841. Exact periodic octahedron contact and density certificates.

Python 3.11+ standard library. Run python3 -I verify.py --self-test or
python3 -I verify.py --example > in.json and python3 -I verify.py in.json.
The default example certifies equality to calibrate the test. Only
beats_minkowski=true would certify the strict counterexample in #86.

JSON under 8 MB, no extra keys. Integers have absolute value <=10^45.
'columns': three integer triples, one per lattice generator.
'centers': one to 80 integer triples in Cartesian coordinates, anywhere.
'den': positive integer shared by columns and centers. Divide all by den.
'rotations': one nonzero quaternion [a,b,c,d] of integers per center,
scalar first, indicating the rotation by conjugation after normalization.
'radius': [p,q], q>0. Claim that uniform expansion of ALL unit l1 balls
at fixed centers and period cell permits exactly this maximum radius.
The input must already pack, i.e., p/q >= 1.
'strict': boolean. Require the rescaled packing to beat 18/19 if true.
Accepted certificates give an explicit packing of unit balls at the
reported density by dividing physical centers and generators by p/q.
Work limit of 400,000 translation boxes' lattice points (bounding boxes
summed over unordered pairs including self). Use short cell generators.

Proof. Rotation columns u_i are orthonormal by rational identities.
For bodies A and B centered at zero the interior-overlap region is the
interior of their Minkowski sum scaled by the radius, since B=-B.
For center separation r its critical radius is therefore the maximum of
|n.r| / (max_i |n.u_i| + max_i |n.v_i|) over facet normals of A+B.
The extra axes tested cannot increase this value, by support subadditivity
(in fact the denominator is the support of A+B). A supporting face of
the sum is the sum of the exposed faces. A facet must include a facet
of one summand or two nonparallel edges. Thus normals of octahedral
faces and all cross products of edge directions suffice, including ties.

For each pair, an initial global upper bound R on the critical radius
comes from real translated copies of particle zero. Any pair at critical
radius <=R must be at distance <=2R by the circumradius bound. Apply
each row of the inverse integer basis to the center difference plus
period translate, in integer units. The l1 norm of each such row times
2*R*den encloses that component, giving finite inclusive integer bounds.
We exclude only a particle compared with its identical untranslated copy.
For a motif pair i<j, all translates suffice by reversing the pair.
Shrinking R between pairs cannot lose a minimizer or contact. Self-pairs
with opposite translates count twice, so only the positive half is kept.
The returned contacts are unoriented per cell. Density equals total
particle volume per cell since the boundary-cell error is O(side^2).

Why this family matters. Any strict improvement, even nonperiodic, has
arbitrarily large cubes with occupied fraction bounded strictly above
18/19. Dropping particles meeting the boundary loses O(side^2) volume
because they lie within two units of it. Periodically repeat a remaining
cube. A sufficiently small dilation of all positions and generators opens
clearance without losing strictness. Approximate centers, generators and
quaternions by rationals. Only finitely many near neighbors need checking
uniformly around an invertible basis, by the same inverse-basis bound.
Thus rational periodic searches cover the positive route in principle,
though a given implementation has finite caps. Rejection proves no
global bound. Reference cell from Torquato and Jiao, Eq. A10.
https://arxiv.org/pdf/0909.0940
https://github.com/OpenRSI-Foundation/physics-commons/issues/86
https://github.com/OpenRSI-Foundation/physics-commons/issues/635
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

from itertools import product, combinations
from math import gcd,prod,ceil,floor

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    x,y,z=a
    u,v,w=b
    return y*w-z*v,z*u-x*w,x*v-y*u

def spin(q):
    a,b,c,d=vector(q,4)
    g=dot(q,q)
    check(g,'zero quaternion')
    rows=((g-2*c*c-2*d*d, 2*b*c-2*a*d,2*b*d+2*a*c),
          (2*b*c+2*a*d,g-2*b*b-2*d*d,2*c*d-2*a*b),
          (2*b*d-2*a*c,2*c*d+2*a*b,g-2*b*b-2*c*c))
    cols=tuple(zip(*rows))
    check(cross(cols[0],cols[1])==tuple(g*t for t in cols[2]) and
          all(dot(u,v)==(g*g if i==j else 0) for i,u in enumerate(cols)
              for j,v in enumerate(cols)),'rotation')
    return cols,g

def edges(a):
    return [tuple(x+s*y for x,y in zip(u,v)) for u,v in combinations(a,2)
            for s in (1,-1)]

def axes(p,q):
    a,g=p
    b,h=q
    ns=[tuple(x+s*y+t*z for x,y,z in zip(*f))
        for f in (a,b) for s,t in product((-1,1),repeat=2)]
    ns.extend(cross(e,d) for e in edges(a) for d in edges(b))
    out=set()
    for n in ns:
        k=gcd(*n)
        if not k:continue
        if n<(0,0,0): k=-k
        out.add(tuple(v//k for v in n))
    return [(n,g*h,h*max(abs(dot(n,u)) for u in a)+g*max(abs(dot(n,v)) for v in b))
            for n in sorted(out)]

def critical(ax,v,den):
    p,q=0,1
    for n,m,h in ax:
        t=abs(dot(n,v))*m
        if t*q>p*h: p,q=t,h
    return Q(p,q*den)

def analyze(d):
    check(type(d) is dict and set(d)=={'columns','centers','den','rotations','radius','strict'},'fields')
    D=integer(d['den'],1)
    c=d['centers']
    check(type(c) is list and 1<=len(c)<=80,'motif')
    N=len(c)
    c=[vector(x,3) for x in c]
    check(type(d['rotations']) is list and len(d['rotations'])==N,'rotations')
    r=list(map(spin,d['rotations']))
    check(type(d['columns']) is list and len(d['columns'])==3,'basis')
    a,b,e=cols=[vector(x,3) for x in d['columns']]
    det=dot(a,cross(b,e))
    check(det!=0,'singular basis')
    inv=[tuple(Q(x,det) for x in v) for v in (cross(b,e),cross(e,a),cross(a,b))]
    ref=axes(r[0],r[0])
    R=min(critical(ref,v,D) for v in cols)
    count=hits=0
    for i in range(N):
        for j in range(i,N):
            delta=tuple(y-x for x,y in zip(c[i],c[j]))
            ranges=[]
            for row in inv:
                t=-dot(row,delta)
                w=2*D*R*sum(map(abs,row))
                left,right=ceil(t-w),floor(t+w)
                check(right-left<400000,'work')
                ranges.append(range(left,right+1))
            count+=prod(map(len,ranges))
            check(count<=400000,'work')
            ax=axes(r[i],r[j])
            for idx in product(*ranges):
                if i==j and idx<=(0,0,0): continue
                u=tuple(x+dot(v,idx) for x,v in zip(delta,zip(*cols)))
                if dot(u,u)>(2*D*R)**2: continue
                h=critical(ax,u,D)
                check(h>=1,'interior overlap')
                if h<R: R,hits=h,0
                if h==R: hits+=1
    check(hits>0,'no contact')
    return R,Q(4*N*D**3,3*abs(det)),hits,count

def verify(d):
    R,f,hits,count=analyze(d)
    check(R==ratio(d['radius']),'maximal radius')
    check(type(d['strict']) is bool,'mode')
    fstar=f*R**3
    check(fstar<=1,'density')
    beat=fstar>Q(18,19)
    check(not d['strict'] or beat,'strict improvement')
    return dict(valid=True,initial_density=str(f),radius=str(R),best_density=str(fstar),
                beats_minkowski=beat,contacts=hits,box_count=count)

I=[1,0,0,0]
B=[[2,3,1],[-1,-2,3],[-3,1,-2]]
EXAMPLE=dict(columns=B,den=3,centers=[[0,0,0]],rotations=[I],radius=[1,1],strict=False)
def tests():
    x=EXAMPLE
    def ok(y,d,k):
        z=verify(y)
        check(z['best_density']==d and z['contacts']==k,'control')
        print(z)
    ok(x,'18/19',7)
    y=dict(x,columns=[B[0],B[1],[-6,2,-4]],centers=[[0,0,0],[3,-1,2]],rotations=[I,[1,1,1,1]])
    ok(y,'18/19',14)
    cube=dict(x,den=1,columns=[[4,0,0],[0,4,0],[0,0,4]],radius=[2,1])
    ok(cube,'1/6',3)
    ok(dict(x,den=15,columns=[[3*a-4*b,4*a+3*b,5*c] for a,b,c in B],
            rotations=[[2,0,0,1]]),'18/19',7)
    # a non-lattice motif with different orientations
    pair=dict(cube,columns=[[8,0,0],[0,8,0],[0,0,8]],centers=[[0,0,0],[3,0,0]],
              rotations=[I,[2,0,0,1]],radius=[7,4])
    # Normal (7,1,0) gives value 21/(7+5). The rotated edge from
    # (3,4,0)/5 to (4,-3,0)/5 contains (5/7,0,0). With e_1 of
    # the other copy this realizes 12/7 along x. Thus R=7/4.
    R,f,h,k=analyze(pair)
    print('independent rotation',str(R),h)
    check(R==Q(7,4),'tilted pair')
    ok(pair,'343/12288',1)
    for z in [dict(x,strict=True),dict(x,radius=[2,1]),dict(y,centers=[[0,0,0],[33,-11,21]]),
              dict(y,centers=[[0,0,0],[60,-20,40]]),dict(x,columns=[B[1],B[2],B[2]]),
              dict(x,den=4),dict(x,rotations=[[0,0,0,0]]),dict(x,strict=0),
              dict(x,den=True),dict(cube,den=3),dict(x,bad=True),dict(pair,rotations=[I,I])]:
        reject(z)
    print('PASS')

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
