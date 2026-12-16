# SPDX-License-Identifier: Apache-2.0
"""PC-90011. Two-sided certificates for unrestricted postselection on fixed circuits.

Python 3.11+, standard library. Run with --example (JSON), --self-test, or file.json.
L = 2,4,6. Number qubits left to right from 0 (most significant basis bit).
layers = L arrays of L-1 gates, each array ordered by increasing even 0-based
bond then increasing odd 0-based bond, the prescribed two layers. Each gate is
a 4x4 Gaussian-integer matrix divided implicitly by the norm of its first
column. Entries are integers or [real,imag] integers up to 10^6 in magnitude.
measure = L lists of sorted distinct qubit indices, total at most three.
The postselection weights w are fractions in record order (lexicographic
chronological measured bits). Integer or p/q strings with numerator and
denominator up to 10^12 in magnitude. gain = exp(r L) > 1 is rational.
success is a positive rational lower claim, cap is an upper claim in [0,1].
dual = one Gaussian-integer vector (length 2^L) or [vector,denominator] with
an integer denominator from 1 through 10^6, divided out explicitly. It gives
a lower witness for the selected mixture. individual = one such witness per
record, used to prove the finite half-mass event in the problem. A zero vector
is allowed on any unused branch. Optionally, reference = dual vector certifying the unselected lower bound. File size at most 1 MB.
The sparse-record work cap is checked before forming density matrices.
These are particular realizations, without a Haar-typical or asymptotic claim.

Write phi(A)=min tr X with X >= A and X^Gamma >=0. Homogeneity gives
phi(A/tr A)=phi(A)/tr A. It is convex by addition of feasible certificates.
Store unnormalized record vectors, with the same product of omitted gate
normalizations in every branch. If v has coefficient matrix V with ||V|| <= 1
then W=v v* satisfies W^Gamma <= I by Schmidt decomposition (eigenvalues
s_i^2 and +/-s_i s_j). Hence tr WA <= tr WX <= tr X by the PPT constraint.
We check I-VV* >= 0 by exact Hermitian elimination. For an upper certificate,
add to A the nonnegative diagonal deficits needed for row diagonal dominance
of A^Gamma, overestimating complex moduli by the sum of absolute real and
imaginary parts. Partial transpose preserves the added diagonal. This makes
X^Gamma PSD and gives an explicit feasible X. Apply this to the unselected
state for the baseline upper bound. The lower bound uses tr A or an optional dual.

For success strictly above cap, verify the stronger impossibility of phi(A)
>= gain * lower * tr A, using the normalized baseline lower bound. Clip the weight
cube to success >= cap. Its vertices have all entries binary except possibly
one on the cut: with two fractional coordinates one can move both directions
at fixed mass. Drop branches of zero mass. Check the convex function
phi(A)-gain*lower*tr A is negative at full-cube vertices above cap and nonpositive
at all cut vertices, using the PPT upper certificate separately at each.
Every point of strictly greater success needs a strictly-above vertex in its
convex combination. Thus even a fractional, arbitrary record policy cannot
surpass the certified cap. No restriction on observer memory or lists is used.
"""
from fractions import Fraction as Q

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def integer(x,lo=-10**6,hi=10**6):
    need(type(x) is int and lo<=x<=hi,'integer')
    return x

def rat(x):
    need(type(x) is int or (type(x) is str and len(x)<=36 and
         all(i.isascii() and i.isdigit() for i in x.split('/'))),'rational')
    v=Q(x)
    need(0<=v and max(v.numerator,v.denominator)<=10**12,'rational range')
    return v

def vec(row,d):
    need(type(row) is list and len(row)==d,'dimension')
    def entry(z):
        if type(z) is int:
            return integer(z),0
        need(type(z) is list and len(z)==2,'complex')
        return integer(z[0]),integer(z[1])
    return list(map(entry,row))

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c

def conj(x):
    return x[0],-x[1]

def dot(x,y):
    a=b=0
    for u,v in zip(x,y):
        s,t=mul(u,v)
        a+=s
        b+=t
    return a,b

def norm(x):
    return sum(a*a+b*b for a,b in x)

def witness(v,d):
    h=1
    if type(v) is list and len(v)==2:
        v,h=v
        h=integer(h,1,10**6)
    v=vec(v,d*d)
    rows=[v[i:i+d] for i in range(0,d*d,d)]
    a=[]
    for i,x in enumerate(rows):
        row=[]
        for j,y in enumerate(rows):
            b,c=dot(x,list(map(conj,y)))
            row.append((Q((i==j)*h*h-b),Q(-c)))
        a.append(row)
    for k in range(d):
        p,b=a[k][k]
        need(b==0 and p>=0,'dual norm')
        if not p:
            need(not any(x or y for x,y in a[k][k:]),'singular dual')
        else:
            for i in range(k+1,d):
                for j in range(k+1,d):
                    b,c=mul(a[i][k],a[k][j])
                    a[i][j]=add(a[i][j],(-b/p,-c/p))
    return list(map(conj,v)),h*h

def circuit(r,L):
    N=1<<L
    A,M=r['layers'],r['measure']
    need(type(A) is type(M) is list and len(A)==len(M)==L,'schedule')
    need(all(type(t) is list for t in M) and sum(map(len,M))<=3,'measurement cap')
    paths=[[(1,0)]+[(0,0)]*(N-1)]
    scale=1
    for gates,sites in zip(A,M):
        need(type(gates) is list and len(gates)==L-1,'layer size')
        for g,i in zip(gates,[*range(0,L-1,2),*range(1,L-1,2)]):
            need(type(g) is list and len(g)==4,'gate size')
            g=[vec(z,4) for z in g]
            b=norm(g[0])
            need(b and all(dot(g[j],list(map(conj,g[k])))==(b*(j==k),0)
                    for j in range(4) for k in range(4)),'not unitary')
            scale*=b
            gap=N>>(i+2)
            for x in paths:
                for j in range(N):
                    if j&(3*gap):
                        continue
                    v=[x[j+t*gap] for t in range(4)]
                    for t in range(4):
                        x[j+t*gap]=dot(g[t],v)
        need(sites==sorted(set(sites)),'measurement order')
        for i in sites:
            mask=N>>(integer(i,0,L-1)+1)
            paths=[[a if bool(j&mask)==bit else (0,0) for j,a in enumerate(x)]
                   for x in paths for bit in (0,1)]
    need(sum(map(norm,paths))==scale,'Born mass')
    return paths,scale

def verify(r):
    need(type(r) is dict and set(r)-{"reference"}==set('L layers measure gain w success cap dual individual'.split()),'fields')
    L=integer(r['L'],2,6)
    need(L%2==0,'parity')
    d=1<<(L//2)
    gain,lo,cap=map(rat,(r['gain'],r['success'],r['cap']))
    need(gain>1 and 0<lo<=cap<=1,'claims')
    paths,total=circuit(r,L)
    n=len(paths)
    w,u=r['w'],r['individual']
    need(type(w) is type(u) is list and len(w)==len(u)==n,'record count')
    w=list(map(rat,w))
    need(max(w)<=1,'probability')
    data=[[(j,z) for j,z in enumerate(v) if z!=(0,0)] for v in paths]
    need(sum(len(x)**2 for x in data)*(n+1)*(1<<n)<=3000000,'work cap')
    p=list(map(norm,paths))
    def envelope(a):
        # Clear the sole possible fractional weight before summing.
        den=max(v.denominator for v in a)
        x={}
        for b,path in zip(a,data):
            h=int(b*den)
            need(h==b*den,'weights')
            if h:
                for i,v in path:
                    for j,t in path:
                        key=i//d*d+j%d,j//d*d+i%d
                        y,z=mul(v,conj(t))
                        x[key]=add(x.get(key,(0,0)),(h*y,h*z))
        diag=[0]*(d*d)
        rad=diag.copy()
        for (i,j),(y,z) in x.items():
            if i==j:
                diag[i]=y
            else:
                rad[i]+=abs(y)+abs(z)
        return Q(sum(map(max,diag,rad)),den)
    baseline=envelope([1]*n)/total
    def test_policy(a,vectors):
        return sum(t*Q(norm([dot(v,x)]),h) for t,(v,h),x in zip(a,vectors,paths))
    P=sum(t*b for t,b in zip(p,w))
    need(P>=lo*total,'success')
    need(test_policy(w,[witness(r['dual'],d)]*n)>=P*baseline*gain,'selected dual')
    mass=0
    for x,t,v in zip(paths,p,u):
        z,h=witness(v,d)
        if Q(norm([dot(z,x)]),h)>=t*baseline*gain:
            mass+=t
    need(2*mass>=total,'event')
    lower=Q(1)
    if "reference" in r:
        lower=max(lower,Q(test_policy([1]*n,[witness(r["reference"],d)]*n),total))
    threshold=gain*lower
    cut=cap*total
    counts=[0,0]
    for mask in range(1<<n):
        a=[(mask>>i)&1 for i in range(n)]
        b=sum(t*v for t,v in zip(a,p))
        if b>=cut:
            e=envelope(a)
            need(e < threshold*b or (b==cut and e==threshold*b),'cap vertex')
            counts[b>cut]+=1
        else:
            for i,t in enumerate(p):
                if not a[i] and b<cut<b+t:
                    a[i]=(cut-b)/t
                    need(envelope(a)<=threshold*cut,'cut vertex')
                    counts[0]+=1
                    a[i]=0
    return dict(valid=True,L=L,gain=str(gain),baseline_upper=str(baseline),baseline_lower=str(lower),
                event_mass_lower=str(Q(mass,total)),success=str(P/total),upper=str(cap),
                cut_vertices=counts[0],above_vertices=counts[1])

def example():
    H=[[1,0,1,0],[0,1,0,1],[1,0,-1,0],[0,1,0,-1]]
    T=[[3,0,4,0],[0,5,0,0],[0,0,0,5],[4,0,-3,0]]
    a=[1,0,0,1]
    b=[1,0,0,-1]
    return dict(L=2,layers=[[H],[T]],measure=[[0],[]],gain='37/25',w=[1,'1/3'],
                success='2/3',cap='2/3',dual=a,individual=[a,b])

def test():
    from copy import deepcopy
    x=example()
    for R,P,t in [('37/25','2/3','1/3'),('49/25','1/2',0),('31/25','4/5','3/5')]:
        print(verify(dict(x,gain=R,success=P,cap=P,w=[1,t])))
    I=[[int(a==b) for a in range(4)] for b in range(4)]
    H,T=[r[0] for r in x['layers']]
    a=[0]*16
    b=[0]*16
    a[0]=b[0]=a[6]=1
    b[6]=-1
    print(verify(dict(x,L=4,layers=[[I,I,t] for t in [H,I,I,T]],measure=[[1],[],[],[]],
                      dual=a,individual=[a,b])))
    phase=deepcopy(x)
    phase['layers'][0][0][2]=[[0,1],0,[0,-1],0]
    print(verify(phase))
    unbalanced=dict(x,layers=[[[[3,0,4,0],[0,5,0,0],[4,0,-3,0],[0,0,0,5]]],[T]],
        success='19/25',cap='19/25',gain='19675/15067',w=['1/3',1],dual=x['individual'][1],
        reference=x['individual'][1])
    print(verify(unbalanced))
    # Padding by two deterministic measurements gives six zero-probability records.
    print(verify(dict(x,L=4,layers=[[I,I,t] for t in [H,I,I,T]],measure=[[0,1,3],[],[],[]],
                      w=[1,0,'1/3']+[0]*5,dual=a,individual=[a,[0]*16,b]+[[0]*16]*5)))
    bad=deepcopy(x)
    bad['layers'][1][0][0][0]=4
    for y in [bad,dict(unbalanced,reference=x['individual'][0]),dict(x,cap='13/20',success='3/5'),dict(x,w=[1,1]),dict(x,dual=[1,0,1,1]),
              dict(x,dual=[0,0,0,0]),dict(x,w=[1,'1/4']),dict(x,w=[1,2]),dict(x,measure=[[1,1],[]]),
              dict(x,gain='14800001/10000000'),dict(x,individual=[[0]*4]*2),dict(x,L=True),
              dict(x,w=[1]),dict(x,measure=[[],[0]])]:
        try:
            verify(y)
        except ValueError as e:
            print('reject',e)
        else:
            raise RuntimeError('false acceptance')
    print('PASS 7 positive and 14 rejection controls')
def unique(pairs):
    d = dict(pairs)
    need(len(d) == len(pairs), 'repeated key')
    return d

def main():
    import json, sys
    need(len(sys.argv) == 2, 'use --self-test, --example, or file.json')
    arg = sys.argv[1]
    if arg == '--example':
        print(json.dumps(example()))
    elif arg == '--self-test':
        test()
    else:
        with open(arg, 'rb') as src:
            data = src.read(1000001)
        need(len(data) <= 1000000, 'oversize')
        print(json.dumps(verify(json.loads(data.decode(), object_pairs_hook=unique))))

if __name__ == '__main__':
    try:
        main()
    except Exception as error:
        import json,sys
        print(json.dumps(dict(valid=False, reason=str(error)[:160])))
        sys.exit(1)
