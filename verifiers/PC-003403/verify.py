# SPDX-License-Identifier: Apache-2.0
"""PC-3403. Uniform exact-instrument rate tests with state-dependent sampled gain.

Python 3.11+, no packages. Run python3 -I verify.py --self-test,
--example > input.json or supply input.json instead. Input below.

Damped qubit at rate gamma>0 toward Bloch z=1. Homodyne observation of
sqrt(kappa) Z with arbitrary fixed efficiency, possibly imperfect, gives
transverse decay d=gamma/2+2 kappa. In a bin of duration t hold
 H = [omega Z + g(s)(y0 X - x0 Y)]/2,  g(s)=g0+g1*s,
where x0,y0,z0 describe the exact sampled posterior and s=x0^2+y0^2.
Assume g nonnegative and known detuning in [-cap,cap], constant in a bin.
In continuous state feedback, expected z-deficit has nominal contraction
at least gamma since its drift is -gamma(1-z)-g(s)s.

We test conditional expected one-step infidelity for the exact Bayesian
instrument on the integrated signal, not for an Euler trajectory. Given
past binned data the control is fixed. The mean end-bin posterior is the
unconditional Lindblad evolution of the start-bin posterior by linearity
and the tower property. Rotate axes so x0=sqrt(s), y0=0. Write w0=1-z0.
The target w0=0 stays fixed. Otherwise beta=s/w0, 0<=beta<=2, and
0<=s<=beta(2-beta). For W=(1-z)/w0, A=sqrt(s)x/w0 and
B=cap sqrt(s)y/(omega w0), the unconditional equations are
 W'=-gamma W-g A,   A'=g s W-d A-cap v B-g beta,
 B'=cap A-d B,    beta'=0,   v=(omega/cap)^2.
For omega=0 take v=0 and use B as a decoupled auxiliary, including cap=0.
Initial data are (1,beta,0,beta). At fixed s this system depends affinely
on beta. It suffices to test both ends beta=1+-sqrt(1-s), that is, the
single pure-state curve s=beta(2-beta). The limiting beta=2 is included
for upper bounds and excluded for violation witnesses.

Stable mode checks W(t)<=exp(-rate*t) simultaneously on the continuum of
times 0<=t<=T, all states and all detunings in the band. This proves
exponential contraction of mean infidelity for arbitrary deterministic
varying periods in that range. Also exp(rate*t_k) times infidelity at
sample k is a nonnegative supermartingale, so almost sure stabilization
holds whenever the sampling times tend to infinity. Failure mode proves
W(T)>1 on a specified pure state and detuning, refuting uniform one-step
contraction there. It makes no claim about long-term instability.

Proof of rigorous enclosures. Use t=T q, beta=2b and v in [0,1]. Compute
Taylor coefficients through N via matrix recurrence. Let D be the tested
sup norm bound on T times the system matrix. The remainder of W is at
most q^(N+1) times 2 D^(N+1)/(N+1)!/(1-D/(N+2)) by the geometric tail.
The analogous scalar bound is used for exp(-rate*t). Subtract both
errors from its difference with W before factoring out q. Certify the
remaining polynomial on a cube using Bernstein coefficient positivity,
including optional dyadic subdivision in b. The coefficient map sends
x^i to binom(j,i)/binom(n,i) at position j for degree n. All transformed
coefficients have a common positive scale, which may be dropped. Witness
mode instead evaluates the lower Taylor enclosure for W at one point.

JSON fields as in --example. gamma, kappa, cap, g0, g1, T and rate are
integer or rational string p/q, up to 9 digits per part. Stable mode uses
0<rate<=gamma. Failure mode sets rate=0, mode="failure" and adds b in
[0,1) and v in [0,1]. Example b=3/4 means beta=3/2 and initial Bloch
vector (sqrt(3)/2,0,1/2). N is integer 4..40, depth 0..6. Size <=4096.
A rejected proof need not imply violation.
"""
from fractions import Fraction as F
from math import comb,factorial,lcm
from functools import lru_cache
import sys,json,re

def need(c,m):
    if not c: raise ValueError(m)

def num(s):
    need(type(s) in (int,str) and re.fullmatch(r'-?[0-9]{1,9}(/[1-9][0-9]{0,8})?',str(s)),'rational')
    return F(s)

def poly(*terms):
    out={}
    for c,p,i,j in terms:
        if not c:continue
        for (a,b),x in p.items():
            k=(a+i,b+j)
            out[k]=out.get(k,0)+c*x
    return {k:x for k,x in out.items() if x}

def remainder(x,n):
    need(x<n+2,'insufficient Taylor order')
    return x**(n+1)/factorial(n+1)/(1-x/(n+2))

@lru_cache(maxsize=100)
def matrix(n):
    z=[comb(n,i) for i in range(n+1)]
    scale=lcm(*z)
    return [[comb(j,i)*(scale//z[i]) for i in range(j+1)] for j in range(n+1)]

def rows(p,n,axis):
    # Keys are q,v,b degrees. Group by the other two axes.
    lines={}
    for key,x in p.items():
        z=key[:axis]+key[axis+1:]
        if z not in lines:lines[z]=[0]*(n+1)
        lines[z][key[axis]]=x
    for z,row in lines.items():
        yield z,[sum(x*y for x,y in zip(v,row)) for v in matrix(n)]

def positive(a,k):
    if min(a)>=0:return 1
    need(k and a[0]>=0 and a[-1]>=0,'Bernstein inconclusive')
    left,right=[],[]
    while a:
        # Each level doubles the scale. Reconcile before the recursive call.
        left.append(a[0]<<(len(a)-1))
        right.append(a[-1]<<(len(a)-1))
        a=[x+y for x,y in zip(a,a[1:])]
    return positive(left,k-1)+positive(right[::-1],k-1)

def certify(p,depth):
    den=lcm(*(x.denominator for x in p.values()))
    p={k:int(x*den) for k,x in p.items() if x}
    if not p:return 0
    n=[max(k[i] for k in p) for i in range(3)]
    for i in (0,1):
        out={}
        for z,row in rows(p,n[i],i):
            for j,x in enumerate(row):
                if x:out[z[:i]+(j,)+z[i:]]=x
        p=out
    return sum(positive(row,depth) for _,row in rows(p,n[2],2))

def verify(u):
    need(type(u)==dict and u.get('mode') in ('stable','failure'),'mode')
    fail=u['mode']=='failure'
    need(u.keys()==EX.keys()|({'b','v'} if fail else set()),'keys')
    N,depth=u['N'],u['depth']
    need(type(N)==type(depth)==int and 4<=N<=40 and 0<=depth<=6,'limits')
    a,k,o,g,l,T,r=[num(u[j] if j in u else '') for j in ('gamma','kappa','cap','g0','g1','T','rate')]
    need(a>0 and T>0 and min(k,o,g,g+l)>=0,'physical')
    G=max(g,g+l)
    d=a/2+2*k
    D=T*max(a+G,d+o+2*G,d+o)
    tail=2*remainder(D,N)
    if fail:
        b,v=num(u['b']),num(u['v'])
        need(r==0 and 0<=b<1 and 0<=v<=1,'witness')
        beta=2*b;s=beta*(2-beta);z=g+l*s
        W,A,B,U=F(1),beta,F(0),beta
        total=W
        for i in range(1,N+1):
            W,A,B,U=(T/i*(-a*W-z*A),T/i*(z*s*W-d*A-o*v*B-z*U),
                      T/i*(o*A-d*B),F(0))
            total+=W
        need(total-tail>1,'failure not certified')
        return dict(valid=True,mode='failure',ratio_lower=str(F((total-tail)*10**12//1,10**12)))
    need(0<r<=a,'rate')
    W={(0,0):F(1)}
    A=U={(1,0):F(2)}
    B={};p={};exp=F(1)
    def gain(X):
        return poly((g,X,0,0),(4*l,X,1,0),(-4*l,X,2,0))
    for i in range(1,N+1):
        h=T/i
        z=poly((4,W,1,0),(-4,W,2,0),(-1,U,0,0))
        W,A,B,U=(poly((-a*h,W,0,0),(-h,gain(A),0,0)),
                 poly((h,gain(z),0,0),(-d*h,A,0,0),(-o*h,B,0,1)),
                 poly((o*h,A,0,0),(-d*h,B,0,0)),{})
        exp*=-r*h
        for (m,j),x in W.items():p[i-1,j,m]=-x
        p[i-1,0,0]=exp-W.get((0,0),0)
    p[N,0,0]=-tail-remainder(T*r,N)
    cells=certify(p,depth)
    return dict(valid=True,mode='stable',period=str(T),rate=str(r),cap=str(o),cells=cells)

EX=dict(mode='stable',gamma=1,kappa='1/4',cap=2,g0=1,g1='5/4',T='6/5',rate='1/100',N=32,depth=4)

def unique(p):
    need(len(dict(p))==len(p),'duplicate')
    return dict(p)

def load(raw):
    need(len(raw)<=4096,'length')
    return json.loads(raw,object_pairs_hook=unique)

def selftest():
    print(verify(EX))
    print(verify(dict(EX,T='243/200',rate='1/10000',N=36)))
    loss=dict(EX,mode='failure',T='609/500',N=40,b='3/4',v=1,rate=0)
    v=verify(loss)
    need(F(v['ratio_lower'])>F(10006,10000),'control')
    print(v)
    prior=dict(EX,T='9619/10000',rate='1/100000',g0=2,g1=0,cap=1,N=25)
    print(verify(prior))
    fail=dict(prior,mode='failure',rate=0,T='96192/100000',b='9999999/10000000',v=1,N=27)
    print(verify(fail))
    print(verify(dict(prior,g0=0,cap=0,T='1/10',rate='9/10',N=9)))
    need(positive([1,-1,1],1)==2,'Bernstein boundary')
    bad=[dict(loss,b=1),dict(loss,b=0),dict(loss,v=0),dict(loss,v='11/10'),
         dict(loss,T='6/5'),dict(loss,b=True),dict(loss,cap=-2),
         dict(EX,kappa=-1),dict(EX,g1=-2),dict(EX,N=4),
         dict(EX,depth=True),dict(prior,T=1),dict(prior,rate=0),
         dict(prior,gamma='1/0'),dict(prior,b=0),dict(prior,rate='3/4')]
    for u in bad:
        try:verify(u)
        except ValueError as exc:print('reject',exc)
        else:raise RuntimeError('false acceptance')
    for raw in [b'{"T":1,"T":2}',b' '*4097]:
        try:load(raw)
        except ValueError:continue
        raise RuntimeError('format')
    print('PASS six positive controls and',len(bad)+2,'rejections')

if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'usage')
        f=sys.argv[1]
        if f=='--self-test':selftest()
        elif f=='--example':print(json.dumps(EX))
        else:
            with open(f,'rb') as src:print(json.dumps(verify(load(src.read(4097)))))
    except (ValueError,ArithmeticError,OSError,TypeError,RecursionError) as e:
        print(json.dumps(dict(valid=False,reason=str(e)[:100])))
        sys.exit(1)
