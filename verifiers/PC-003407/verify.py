# SPDX-License-Identifier: Apache-2.0
"""PC-3407. Exact global mixing, stationary leakage and first passage certificates.

Python >=3.11. Use python3 -I verify.py --self-test, --example > input.json
or python3 -I verify.py input.json. Only standard library modules are used.

Model and proof
---------------
A qubit is monitored by homodyning C=sqrt(s) |1><1|/2 with unit efficiency,
with no Hamiltonian. Unobserved raising and lowering jumps have intensities
a(z), b(z), respectively, functions of z=rho_11. Thus the innovations SME
has population drift f=a(1-z)-bz, noise sqrt(s) z(1-z), and generator
Lh=f h'+s z^2(1-z)^2 h''/2. The complex off-diagonal u has drift
-[(a+b)/2+s/8]u and noise sqrt(s)(1/2-z)u with the same Brownian motion.
The target is |0>. Both rates are required to be strictly positive even
at the endpoints. This is continuous nonlinear state feedback.

The scalar equation is Lipschitz on [0,1], with zero noise and inward
drift at each boundary (extend by clamping, apply comparison). It preserves
order for two solutions with the same noise. The joint process stays in
the compact density space: by Ito, z(1-z)-|u|^2 has a nonnegative forcing
a(1-z)^2+b z^2, drift coefficient -(a+b)-s z(1-z) and multiplicative
noise sqrt(s)(1-2z), so variation of constants preserves its sign. Thus
the process is Feller and has a stationary law by compact time averaging.

Require f' <= -r and (a+b)/2+s/8 >= r > 0. Order and the mean difference
equation give E|z_t-z'_t|<=exp(-rt)|z_0-z'_0|. The multiplicative solution
for u has fixed phase so E|u_t|<=exp(-rt)|u_0|. Every stationary law is
diagonal. Synchronous coupling with any stationary solution, using
trace distance cost ||rho-rho'||_1 <= 2(|z-z'|+|u-u'|), gives W1 <=
3 exp(-rt) for every initial state. Coupling two stationary laws gives
uniqueness. The estimate is a convergence-to-stationarity bound.

A polynomial y=h' with l<=z-Lh<=u proves E_stationary z in [l,u] by
integration. For an upward exit at z=q from x<q, take another y=h' on
[0,q] and J=h(x)-h(q)>0. Prove J/B<=-Lh<=J/A. Ito up to exit or time t
and boundedness of h first give a uniform bound on E[min(t,exit)].
Continuity, dominated and monotone convergence then give A<=E[exit]<=B.
Every polynomial inequality is checked on the entire closed interval by
exact Bernstein coefficient bounds after dyadic subdivision. Rejection
can mean insufficient subdivision or an inadequate certificate.

Input: exact keys shown by --example. up and down are increasing monomial
coefficient lists of degree <=8. s is the squared output contrast, floor
a common positive lower rate, rate the requested mixing rate. mean and
passage are [lower,upper]. start and exit are x,q. The y lists have
degree <=31 in Chebyshev basis T_j(2z/L-1) for L=1 and L=q respectively.
Divide both lists by scale. depth is integer 0..12. Other numbers are
integers or signed rational strings p/q with positive denominator, each
part at most 36 decimal digits. Maximum file length 32768 bytes.
"""
from fractions import Fraction as F
from math import comb
import re,sys,json

def need(test,msg):
    if not test: raise ValueError(msg)

def rat(x):
    need(type(x) in (str,int) and re.fullmatch(r'-?[0-9]{1,36}(/[1-9][0-9]{0,35})?',str(x)), 'rational')
    return F(x)

def vec(v,n):
    need(type(v)==list and 1<=len(v)<=n,'vector')
    return list(map(rat,v))

def plus(a,b):
    c=[F(0)]*max(len(a),len(b))
    for v in (a,b):
        for j,x in enumerate(v): c[j]+=x
    return c

def times(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c

def neg(p): return [-x for x in p]
def diff(p): return [i*x for i,x in enumerate(p) if i] or [F(0)]

def cheby(vals,L):
    t=[-1,2/L]
    old,cur=[1],t
    y=[vals[0]]
    for v in vals[1:]:
        y=plus(y,times(cur,[v]))
        old,cur=cur,plus(times(times(t,[2]),cur),neg(old))
    return y

def certify(p,L,d,msg):
    n=len(p)-1
    a=[x*L**j/comb(n,j) for j,x in enumerate(p)]
    b=[sum(a[j]*comb(i,j) for j in range(i+1)) for i in range(n+1)]
    def check(c,k):
        if min(c)>=0: return 1
        need(k>0 and c[0]>=0 and c[-1]>=0,msg)
        left,right=[],[]
        while c:
            left.append(c[0])
            right.append(c[-1])
            c=[(u+v)/2 for u,v in zip(c,c[1:])]
        return check(left,k-1)+check(right[::-1],k-1)
    return check(b,d)

def verify(v):
    need(type(v)==dict and v.keys()==EX.keys(),'fields')
    d=v['depth']
    need(type(d)==int and 0<=d<=12,'depth')
    c,r,s,x,q,h=map(lambda k:rat(v[k]),('floor','rate','s','start','exit','scale'))
    a,b=vec(v['up'],9),vec(v['down'],9)
    lo,hi=vec(v['mean'],2)
    A,B=vec(v['passage'],2)
    need(min(c,r,s,h)>0 and 0<=x<q<1 and 0<=lo<=hi<=1 and 0<A<=B,'domain')
    one=F(1)
    f=plus(times(a,[1,-1]),times(b,[0,-1]))
    g=[0,0,s/2,-s,s/2]
    polys=[(plus(a,[-c]),one,'raising floor'),(plus(b,[-c]),one,'lowering floor'),
           (plus(neg(diff(f)),[-r]),one,'slope'),
           (plus(plus(a,b),[s/4-2*r]),one,'decoherence')]
    def test(k,L):
        y=cheby([v0/h for v0 in vec(v[k],32)],L)
        return y,neg(plus(times(f,y),times(g,diff(y))))
    _,mean=test('mean_y',one)
    mean=plus(mean,[0,1])
    y,loss=test('exit_y',q)
    J=sum(v0*(x**i-q**i)/i for i,v0 in enumerate(y,1))
    need(J>0,'orientation')
    for p,l,u,L,msg in [(mean,lo,hi,one,'mean'),(loss,J/B,J/A,q,'passage')]:
        polys.extend([(plus(p,[-l]),L,msg+' lower'),(plus(neg(p),[u]),L,msg+' upper')])
    cells=sum(certify(p,L,d,m) for p,L,m in polys)
    return dict(valid=True,rate=str(r),mean=list(map(str,[lo,hi])),
                passage=list(map(str,[A,B])),cells=cells)

EX=dict(s=2,up=[1],down=[1,4],floor=1,rate='5/4',depth=10,start=0,exit='1/2',
        scale=10**15,mean=['3008224650/10000000000','3008224652/10000000000'],
        passage=['23198417/10000000','23198418/10000000'],
        mean_y=[-204540917277232,76472429974815,-14648394400157,3668049414012,-1023136440125,312420365581,-101776567501,35003660860,-12585661931,4701912340,-1815729565,721986752,-294647365,123094606,-52526258,22851188,-10119667,4556779,-2085382,970086,-457035,214852,-96745,32233],
        exit_y=[-6491447941139000,-8924422825999379,-5274552993908801,-2734832946593279,-1293448812404596,-568690567035394,-235869751250455,-93176138299365,-35324497208449,-12923849978426,-4583962025410,-1581799340734,-532643123486,-175441510056,-56645626038,-17958655653,-5599407276,-1719167047,-520408978,-155340253,-46005587,-13313702,-3688399,-1718857])

def unique(pairs):
    need(len(dict(pairs))==len(pairs),'duplicate')
    return dict(pairs)

def decode(raw):
    need(len(raw)<=32768,'length')
    return json.loads(raw,object_pairs_hook=unique)

def selftest():
    print(verify(EX))
    const=dict(EX,up=[3],down=[1],scale=1,mean_y=['-1/4'],exit_y=[-1],
               rate=2,mean=['3/4','3/4'],passage=['1/6','1/2'])
    print(verify(const))
    print(verify(dict(const,start='1/4',passage=['1/12','1/4'])))
    bad=[dict(EX,up=[1,-1,1]),dict(EX,s=0),dict(EX,rate='1251/1000'),
         dict(EX,mean=[0,'3/10']),dict(EX,start='1/10'),
         dict(EX,exit='1/3'),dict(EX,passage=[1,2]),dict(EX,exit_y=[1]),
         dict(EX,mean_y=EX['mean_y'][:-3]),dict(EX,scale=True),dict(EX,depth=0),
         dict(const,rate=5),dict(const,mean=['3/4','3/4'],exit_y=[0])]
    for v in bad:
        try: verify(v)
        except ValueError as e: print('reject',e)
        else: raise RuntimeError('false acceptance')
    for r in [b'{"s":2,"s":2}',b' '*32769]:
        try:decode(r)
        except ValueError:continue
        raise RuntimeError('format')
    print('PASS 3 positives,',len(bad)+2,'negatives')

if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'usage')
        f=sys.argv[1]
        if f=='--self-test': selftest()
        elif f=='--example': print(json.dumps(EX))
        else:
            with open(f,'rb') as handle: print(json.dumps(verify(decode(handle.read(32769)))))
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as err:
        print(json.dumps(dict(valid=False,reason=str(err)[:100])))
        sys.exit(1)
