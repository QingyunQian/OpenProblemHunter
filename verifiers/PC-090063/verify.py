# SPDX-License-Identifier: Apache-2.0
"""PC-90063. Exact obstruction for nonunital sparse moving-site feedback.

Python 3.11+ standard library. Use --example (JSON), --self-test or file.json.
The controller has the form F = sum (a+b*t) P, with common 0<=t<=1; its
terms P are Pauli words on affine sites s*D+j. The integer D=D(gamma) must
tend to infinity with gamma*D -> 0. t may depend arbitrarily on gamma.
A finite set of fixed Pauli observables is exhibited for which simultaneous
memory fails already at beta=0. The verifier makes no statement on feedback
families outside these certificates or those for which it is inconclusive.

JSON keys: feedback = list of 1..10 terms [a,b,[[s,j,letter],...]], up to
6 distinct sites per word. s,j are integers of magnitude <=1000. Letters X,
Y,Z. sign = +/-1. gap = a positive certified signed drift margin. a,b,gap
are integers or p/q strings, absolute numerator and positive denominator
<= 10^6. split = 1..64, number of equal subintervals in t. Limits include
1 MB of JSON and a squared-norm work budget; the code reports failures.

Derivation. Take the thermodynamic limit first, with D fixed. For sufficiently
large D all distinct affine pairs involved are distinct sites. For each
fixed gamma the dynamics has finite range and the initial infinite-temperature
state and generator are translation invariant. Energy per site has derivative
gamma times the expectation of the one-jump drift
  G = 4 X_0 + {Z_0,C} + i[F,C]/2,       C = i[F,H].
Indeed the Hamiltonian term conserves the total and the remaining expression
follows by expanding the dissipator with jump Z-iF AND the feedback Hamiltonian
{Z,F}/2. Only bonds meeting F enter C. This integrated identity follows first
on periodic rings, then for each fixed duration by the problem's local limit
and a size-independent bound on G for fixed D. No uniform-in-gamma limit
interchange is needed.

Use translation invariance to shift each Pauli word in G separately to its
first site. Write the resulting observable as c I + A + B. A uses fixed sites,
B contains all remaining words. This decomposition is only used in expectation.
We uniformly verify ||F|| <= 1 and sign*c - ||B|| >= gap>0 using full Pauli
squares. Coefficient bounds use Bernstein convex hulls after subdivision.
In a cell, each Bernstein coefficient of the nonidentity-word part of a
square has operator norm at most the sum of absolute Pauli coefficients.
For the signed gap, prove sign*c-gap >= 0 and
(sign*c-gap)^2 I - B^2 >= 0 coefficient by coefficient in the same basis.
Let M bound the coefficient l1 norm of A and let epsilon be the largest
absolute expectation change among the returned nonidentity fixed Pauli
words (including the terms of h_0), over 0<=time<=T. At infinite temperature
each starts at zero. Thus sign*<G> >= gap - M epsilon along the actual
trajectory, while |<h_0>_T| <= (7/2) epsilon. Integration yields
  epsilon >= gap * gamma*T / (7/2 + M * gamma*T).
In particular memory requires gamma*T -> 0. Divergent D can be arbitrary
subject to the stated condition, and the conclusion is uniform in t. If
needed one can truncate the feedback to zero at large gamma, since the
algebra only models sufficiently small gamma. No clustering of time-evolved
states or factorization at distant sites is assumed.
"""
from fractions import Fraction as Q
from math import comb
from itertools import combinations

def need(ok,s):
    if not ok:
        raise ValueError(s)

def integer(x,a,b):
    need(type(x) is int and a<=x<=b,'integer range')
    return x

def rat(x):
    need(type(x) is int or (type(x) is str and len(x)<=21 and
         all(p.isascii() and p.lstrip('-').isdigit() for p in x.split('/'))),'rational')
    q=Q(x)
    need(max(abs(q.numerator),q.denominator)<=10**6,'large scalar')
    return q

def plus(a,b):
    return tuple((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
                 for i in range(max(len(a),len(b))))

def times(a,b):
    p=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            p[i+j]+=x*y
    return tuple(p)

def add(out,p,a):
    v=plus(out.get(p,()),a)
    if any(v):
        out[p]=v
    else:
        out.pop(p,None)

def product(p,q):
    out=dict(p)
    e=0
    for x,b in q:
        a=out.pop(x,None)
        if a is None:
            out[x]=b
        elif a!=b:
            e += 1 if a+b in ('XY','YZ','ZX') else -1
            out[x]=next(c for c in 'XYZ' if c!=a and c!=b)
    return e%4,tuple(sorted(out.items()))

def pair(A,B,anti=False):
    # i[A,B] for anti=False, {A,B} otherwise.
    factors=(2,0,-2,0) if anti else (0,-2,0,2)
    out={}
    for p,a in A.items():
        for q,b in B.items():
            h,r=product(p,q)
            if factors[h]:
                add(out,r,tuple(factors[h]*z for z in times(a,b)))
    return out

def drift(F):
    H={}
    for p in F:
        for (s,j),_ in p:
            H[(((s,j),'X'),)]=(Q(-2),)
            H[(((s,j),'Z'),)]=(Q(-1,2),)
            for k in (j-1,j):
                H[(((s,k),'Z'),((s,k+1),'Z'))]=(Q(-1),)
    C=pair(F,H)
    out=pair({(((0,0),'Z'),):(Q(1),)},C,True)
    add(out,(((0,0),'X'),),(Q(4),))
    for p,v in pair(F,C).items():
        add(out,p,tuple(x*Q(1,2) for x in v))
    anchored={}
    for p,v in out.items():
        s,j=p[0][0] if p else (0,0)
        add(anchored,tuple(((a-s,b-j),z) for (a,b),z in p),v)
    c=anchored.pop((),(Q(0),))
    A={p:v for p,v in anchored.items() if all(x[0]==0 for x,z in p)}
    B={p:v for p,v in anchored.items() if p not in A}
    return c,A,B

def square(F):
    out={}
    for a in F.values():
        add(out,(),times(a,a))
    for (p,a),(q,b) in combinations(F.items(),2):
        e,r=product(p,q)
        if not e%2:
            add(out,r,tuple((2 if not e else -2)*x for x in times(a,b)))
    return out

def bern(a,n,r,d):
    # t=(r+u)/d, expand in degree n Bernstein basis in u.
    need(len(a)<=n+1,'degree')
    b=[sum(a[j]*Q(comb(j,k)*r**(j-k),d**j) for j in range(k,len(a)))
       for k in range(n+1)]
    return [sum(b[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]

def budget(d,n,r,k):
    z=[0]*(n+1)
    for v in d.values():
        for i,a in enumerate(bern(v,n,r,k)):
            z[i]+=abs(a)
    return z

def dominates(left,right,n,k,msg):
    center=plus(left,tuple(-x for x in right.get((),())))
    rest={p:v for p,v in right.items() if p}
    for r in range(k):
        need(all(a>=b for a,b in zip(bern(center,n,r,k),budget(rest,n,r,k))),msg)

def verify(x):
    need(type(x) is dict and set(x)=={'feedback','split','sign','gap'},'fields')
    k=integer(x['split'],1,64)
    sign=integer(x['sign'],-1,1)
    gap=rat(x['gap'])
    need(sign and gap>0,'margin')
    F={}
    terms=x['feedback']
    need(type(terms) is list and 1<=len(terms)<=10,'number of terms')
    for a,b,row in terms:
        need(type(row) is list and len(row)<=6,'word')
        term={}
        for s,j,z in row:
            loc=integer(s,-1000,1000),integer(j,-1000,1000)
            need(loc not in term and z in ('X','Y','Z'),'site')
            term[loc]=z
        add(F,tuple(sorted(term.items())),(rat(a),rat(b)))
    dominates((Q(1),),square(F),2,k,'controller norm')
    c,A,B=drift(F)
    m=plus(tuple(sign*v for v in c),(-gap,))
    need(all(min(bern(m,2,i,k))>=0 for i in range(k)),'signed drift')
    need(len(B)**2<=40000,'square size')
    B2=square(B)
    need(k*len(B2)<=32000,'work cap')
    dominates(times(m,m),B2,4,k,'remote drift')
    M=max(max(budget(A,2,i,k)) for i in range(k))
    words=[[[j,z] for (s,j),z in p] for p in sorted(A)]
    for w in [[[0,'Z'],[1,'Z']],[[0,'X']],[[0,'Z']]]:
        if w not in words:
            words.append(w)
    return dict(valid=True,gap=str(gap),sign=sign,M=str(M),remote_terms=len(B),
                epsilon_lower_at_inverse_rate=str(gap/(Q(7,2)+M)),fixed_observables=words)

def example():
    return dict(feedback=[['3/5','1/10',[[0,0,'Y']]],['2/5','-1/10',[[1,0,'Z']]]],
                sign=-1,split=2,gap='8/5')

def dense_control():
    # Independent Frobenius comparison on a four-site open segment.
    # Endpoint bonds omitted here commute with the controls. Use exact
    # dyadic test inputs small enough for binary64 arithmetic to be exact.
    N=16
    def plus(*terms):
        return [[sum(t[i][j] for t in terms) for j in range(N)] for i in range(N)]
    def prod(x,y):
        return [[sum(x[i][k]*y[k][j] for k in range(N)) for j in range(N)] for i in range(N)]
    def scale(x,t):
        return [[a*t for a in row] for row in x]
    def mat(j,z):
        P={'X':[[0,1],[1,0]],'Z':[[1,0],[0,-1]],'Y':[[0,-1j],[1j,0]]}[z]
        return [[P[x>>j&1][y>>j&1] if (x^y)&~(1<<j)==0 else 0 for y in range(N)] for x in range(N)]
    X,Y,Z=[[mat(j,z) for j in range(4)] for z in 'XYZ']
    H=plus(*(scale(x,-2) for x in X),*(scale(z,-0.5) for z in Z),
           *(scale(prod(Z[j],Z[j+1]),-1) for j in range(3)))
    F=plus(scale(Y[1],0.5),scale(prod(Z[1],X[2]),0.25))
    L=plus(Z[1],scale(F,-1j))
    J=plus(Z[1],scale(F,1j))
    W=scale(plus(prod(Z[1],F),prod(F,Z[1])),0.5)
    G=plus(scale(prod(W,H),1j),scale(prod(H,W),-1j),prod(J,prod(H,L)),
           scale(prod(prod(J,L),H),-0.5),scale(prod(H,prod(J,L)),-0.5))
    c,A,B=drift({(((0,0),'Y'),):(Q(1,2),),(((0,0),'Z'),((0,1),'X')):(Q(1,4),)})
    # Compare expectations in every cyclic orbit of product pure states,
    # an informationally complete set after averaging translations.
    states=[((1,0,0)),((0,1,0)),((0,0,1)),((0,0,-1))]
    from itertools import product as tuples
    def expected(s):
        a=c[0]
        for p,t in A.items():
            r=t[0]
            for (_,j),z in p:
                r*=s[j]['XYZ'.index(z)]
            a+=r
        return a
    def actual(s):
        xs=[[1+z,x-1j*y,x+1j*y,1-z] for x,y,z in s]
        ans=0
        for i in range(N):
            for j in range(N):
                w=G[i][j]
                for k in range(4):
                    w*=xs[k][2*(j>>k&1)+(i>>k&1)]
                ans+=w
        return ans/N
    for row in tuples(states,repeat=4):
        rotations=[row[j:]+row[:j] for j in range(4)]
        need(not B and sum(actual(s) for s in rotations)==sum(expected(s) for s in rotations),
             'direct feedback check')
    print('PASS 256 exact dyadic tests vs direct 16x16 jump and Hamiltonian')

def test():
    dense_control()
    x=example()
    r=verify(x)
    print(r)
    a=[[0,0,'Y']]
    b=[[1,0,'Z']]
    p=dict(x,feedback=[[1,0,a]],gap=8)
    need(verify(p)['M']=='13','Y drift')
    print(verify(p))
    for row in [[[0,0,'Y'],[1,0,'Z']], [[-2,3,'Y'],[2,0,'Z']],[[0,0,'X'],[1,0,'Y']]]:
        print(verify(dict(x,feedback=[['3/4',0,a],['1/8',0,row]],gap=1)))
    print(verify(dict(p,feedback=[[-1,0,a]],sign=1)))
    C=drift({(((0,0),'Y'),):(Q(1),)})
    need(C[0]==(-8,) and not C[2], 'identity')
    for z in [dict(x,sign=1),dict(x,gap='16001/10000'),dict(x,gap=0),dict(x,split=True),
              dict(p,feedback=[[1,'1/20',a]]),dict(p,feedback=[['9/10',0,a],['1/2',0,b]]),
              dict(p,feedback=[[1,0,a+a]]),dict(p,feedback=[[1,0,[[0,0,'Z']]]]),
              dict(x,feedback=[['1/2',0,a],['1/2',0,b]]),
              dict(x,feedback=[[1,0,a+b]]),dict(x,feedback=[[1,0,[[1,0,'Y']]]])]:
        try:
            verify(z)
        except ValueError as e:
            print('reject',e)
        else:
            raise RuntimeError('false acceptance')
    print('PASS 6 positives and 11 rejection controls')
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
