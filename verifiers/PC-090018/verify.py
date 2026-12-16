# SPDX-License-Identifier: Apache-2.0
"""PC-90018. Positive-vector certificates for rigorous disorder bounds.

Python 3.11+ stdlib. Run python3 -I verify.py --self-test and
python3 -I verify.py --example > in.json then python3 -I verify.py in.json
JSON <= 8 MB, all fields mandatory. Pairs are [numerator,denominator],
integers bounded by 10^45 in absolute value with positive denominator.

  K           trial pair coupling in [1/2,1], counted ONCE per pair
  a           proposed magnetization ceiling in (0,1), 2 K a^2 < 1
  delta       positive field increment, pair <=1
  memory      R in 1..18 (history mask has most recent spin at bit 0)
  rounds      0..5000 positive-vector iterations, (rounds+1)2^R <= 3e7
  seeds       null for ones, or [v0, vdelta], each 2^R integers 1..10^45

K,a,delta are rational pairs. With rounds=0 one can check externally
computed positive vectors directly. Only the final inequalities matter.
Acceptance proves t_c < 1/K, using the ordered-phase jump theorem below.
Rejection is inconclusive. One-sided bounds do not give a 0.006 bracket.

Comparison. In a length-N free segment at uniform field h>0 put b_i=1
for a minus spin. Let U be an upper bound for sum_{r>=1} 1/r^2.
Dominate the Gibbs measure in spin order by the model with relative
Boltzmann weight
  exp[(-4 K U - 2 h) sum_i b_i + 4 K sum_{i<j, j-i<=R} b_i b_j/(i-j)^2].
Indeed, in the true segment law the minus-vs-plus conditional log odds
at i are -2h -2K sum_{j!=i} 1/(i-j)^2 +4K sum_{j!=i} b_j/(i-j)^2.
Our surrogate decreases the constant term and drops nonnegative terms,
so decreases minus probability at fixed neighbors. Both probabilities
increase in the minus bits. Coupled single-site heat baths with shared
uniforms preserve domination and converge in finite volume by positivity.
Convexity of 1/x^2 bounds the zeta tail from n+1 by the integral from
n+1/2 to infinity. U rounds this upper bound UP once, fixed for all h.

Write T(h) for the transfer on masks b. Append plus with weight 1 or
minus with weight
  w(b,h)=exp[-4 K U - 2 h + 4 K sum_{j=1..R} bit_{j-1}(b)/j^2].
Shift left, retain R bits. The surrogate log partition function per
spin, with the all-plus field factor restored, equals
  p_N(h) = h + (1/N) log (T(h)^N 1)[0].
The initial mask is zero, so there are no pair terms with fictitious
minus spins. Its derivative is the surrogate mean magnetization.
For positive vectors v0,vd we certify
  T(0) v0 >= L v0,   T(delta) vd <= H vd,   H/L < exp((a-1) delta).
Iteration and comparison of these vectors with constant multiples of 1
give liminf p_N(0)>=log L and limsup p_N(delta)<=delta+log H.
For 0<h<delta, convexity and |p'_N|<=1 imply
  p'_N(h) <= (p_N(delta)-p_N(0)+h)/(delta-h).
Take N to infinity first, then h down to zero. Domination gives
  m <= 1 + log(H/L)/delta < a
in the units and order of limits of #174. The strict final comparison
persists for K' slightly greater than K by continuity of the exact row
ratios with the same vectors, as does 2 K' a^2 < 1.

External theorem used. In the ordered phase K'>K_c=1/t_c one has
2 K' m^2 >= 1 (Aizenman, Chayes, Chayes and Newman, as normalized
in #174 and Luijten and Messingfeld, p.2 before Eq.1). No conjecture
of equality at the jump is used. For the second-moment formulation
note that m bounds limsup sqrt(E_0 M_N^2) above for M_N the spin average.
For any 0<s below that limsup, along a subsequence P_0(M_N>s) is
bounded below by a positive constant c by symmetry and |M_N|<=1.
Thus log[Z_N(h)/Z_N(0)] >= Nhs + log c there. Convexity gives the
claim by the same order of limits. Periodic images change log Z_N by
O(log N) at most, since the added absolute interaction per segment
is bounded by K times sum_{i inside, j outside} 1/(i-j)^2=O(log N).
If t_c >= 1/K then such a K' would be ordered, a contradiction.

Sources
https://github.com/OpenRSI-Foundation/physics-commons/issues/174
https://arxiv.org/pdf/cond-mat/0104175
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

from math import ceil

S=1<<88
def zeta_ceiling(n):
    u=sum(Q(1,j*j) for j in range(1,n+1))+Q(2,2*n+1)
    return Q(ceil(10**12*u),10**12)

U=zeta_ceiling(1024)

def exponential(x):
    # At y=|x| the omitted tail starts at term 65. Each subsequent
    # ratio is <= y/66, so the geometric majorant bounds the sum.
    y=abs(x)
    check(y<=10,'exponent')
    term=lo=Q(1)
    for j in range(1,65):
        term=term*y/j
        lo+=term
    hi=lo+term*y/65/(1-y/66)
    if x<0: lo,hi=1/hi,1/lo
    return int(S*lo),ceil(S*hi)

def weights(K,h,R,upper):
    w=[exponential(-4*K*U-2*h)[upper]]
    for j in range(1,R+1):
        f=exponential(4*K/(j*j))[upper]
        w=w+[(z*f+(S-1 if upper else 0))//S for z in w]
    return w

def row_bound(w,v,steps,upper):
    n=len(w)
    # Rounding here merely selects a positive test vector.
    for _ in range(steps):
        u=[S*v[2*i]+a*v[2*i+1] for i,a in enumerate(w[:n//2])]
        u.extend(S*v[2*i]+a*v[2*i+1] for i,a in enumerate(w[n//2:]))
        shift=max(0,max(u).bit_length()-128)
        v=[max(1,t>>shift) for t in u]
    # Final row comparisons use exact cross products.
    num=den=0
    for i,a in enumerate(w):
        j=2*i % n
        p,q=S*v[j]+a*v[j+1], S*v[i]
        if not den or (p*den>num*q if upper else p*den<num*q):
            num,den=p,q
    return Q(num,den)

EXAMPLE=dict(K=[61,100],a=[181,200],delta=[1,4000],memory=10,
             rounds=80,seeds=None)

def verify(d):
    check(type(d) is dict and set(d)==set(EXAMPLE),'fields')
    K,a,delta=map(ratio,(d['K'],d['a'],d['delta']))
    check(Q(1,2)<=K<=1 and 0<a<1 and 0<delta<=1,'parameters')
    check(2*K*a*a<1,'jump')
    R=integer(d['memory'],1,18)
    n=1<<R
    steps=integer(d['rounds'],0,5000)
    check((steps+1)*n<=30000000,'work cap')
    seeds=d['seeds']
    if seeds is None: seeds=[[1]*n]*2
    check(type(seeds) is list and len(seeds)==2,'seeds')
    for v in seeds:
        check(type(v) is list and len(v)==n,'dimension')
        for t in v: integer(t,1)
    L=row_bound(weights(K,0,R,False),seeds[0],steps,False)
    H=row_bound(weights(K,delta,R,True),seeds[1],steps,True)
    cut=Q(exponential((a-1)*delta)[0],S)
    check(H<L*cut,'pressure')
    return dict(valid=True,strict_tc_upper=str(1/K),K=str(K),
                ceiling=str(a),states=n,L=str(L),H=str(H),
                exp_floor=str(cut),jump_margin=str(1-2*K*a*a))

def tests():
    print(verify(EXAMPLE))
    y=dict(EXAMPLE,K=[14,25],a=[93,100],memory=1,rounds=16)
    print(verify(y))
    z=dict(y,K=[29,50],memory=2,a=[23,25],rounds=26,
           seeds=[[2,3,5,7],[4,1,3,2]])
    print(verify(z))
    # Nontrivial explicit transfer seeds, generated from the R=1 test.
    vectors=[]
    for h in (0,Q(1,4000)):
        b,c=weights(Q(14,25),h,1,False)
        r,s=S,S
        for _ in range(16):r,s=r+b*s//S,r+c*s//S
        vectors.append([r,s])
    print(verify(dict(y,rounds=0,seeds=vectors)))
    # Exact two-state control: weights (1/4,1/2), vector (2,3).
    # Ratios (11/8,7/6) give both endpoints without diagonalization.
    for flag,goal in [(False,Q(7,6)),(True,Q(11,8))]:
        check(row_bound([S//4,S//2],[2,3],0,flag)==goal,'row orientation')
    # For four remembered neighbors, all powers and signs can also
    # be checked using the unsplit exponential.
    for b in range(16):
        k=Q(3,5)
        h=Q(1,10)
        x=-4*k*U-2*h+4*k*sum(Q((b>>(i-1))&1,i*i) for i in range(1,5))
        lo,hi=exponential(x)
        check(weights(k,h,4,False)[b]<=lo<=hi<=weights(k,h,4,True)[b],
              'factored weight')
    reject(dict(y,rounds=0),'pressure')
    reject(dict(y,a=[9,10]),'pressure')
    reject(dict(y,K=[25,32],a=[4,5]),'jump')
    reject(dict(EXAMPLE,K=[321,500],a=[88,100]),'pressure')
    for bad in (dict(y,K=[1,0]),dict(y,K=[False,2]),dict(y,delta=[0,1]),
                dict(y,seeds=[[1],[2]]),dict(y,seeds=[[1,2],[0,1]]),
                dict(y,memory=0),dict(y,rounds=-1),dict(y,memory=18,rounds=5000),
                dict(y,additional=1),dict(y,K=[101,100])):
        reject(bad)
    print('PASS 4 positives, 2 exact row bounds, 16 weights, 14 negatives')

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
