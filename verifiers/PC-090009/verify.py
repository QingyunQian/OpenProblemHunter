# SPDX-License-Identifier: Apache-2.0
"""PC-90009. Exact all-length certificates for multichannel amplifiers.
Python 3.11+, standard library. Run python3 -I verify.py --self-test
or python3 -I verify.py --example > input.json and
python3 -I verify.py input.json

Input: JSON object with the fields below, <=64 KiB. Scalars are integers or
strings p/q with each component <=20 decimal digits, denominator positive.
The scale is J=1. Supply q, s and a>b>0, lists v>=0 and mu>0 of length
2..8, and the d by d real orthogonal matrix U. These define, in the
physical orthonormal basis,
   T_+ = a U diag(v), T_- = b U diag(v), T_0 = -i U diag(mu).
The finite list lyapunov contains 1..16 pairs [endpoint,P], endpoints
strictly increasing from a leftmost initial zero. Each P is symmetric real
positive definite and certifies its closed interval (see proof). The last
endpoint must bound 2 sqrt(ab) from above. Submit a rational bracket root
[lo,hi] for exp(-alpha) establishing a strict advantage over the scalar
optimum. Also supply L from 2 through 256 and an exact rational G for the
maximum opposite-end response at this length, at most 8192 bits in JSON
integer or integer-string numerator and denominator (2500 digits each).
Rejection need not prove instability. This is a sufficient test only.

Proof. The model and scalar comparison are proposal #298. The left rotation
construction in #309 motivates this multichannel parametrization. The test
allows several dispersive channels, arbitrary orthogonal output mixing and
a partition of the energy segment with separate Lyapunov certificates.

Orthogonality makes the hopping budget (a+b) max(v). Each singular value
comes from an ellipse v_j (a+b) cos k + i[v_j(a-b) sin k - mu_j].
The squared modulus is concave in sin k. Its minimum is therefore the
squared distance to zero at the top of the ellipse. Each winding is one
for mu_j<v_j(a-b) and zero for mu_j>v_j(a-b). Flat channels never wind.

Simultaneously conjugating all open-chain channels by diag((b/a)^(j/2))
symmetrizes both shift coefficients. This site-dependent similarity
commutes with onsite mixing. The sine transform in site space then reduces
i H_L to matrices B(E)=U diag(mu+i E v), E=2 sqrt(ab) cos(pi j/(L+1)).
At both ends of each interval test
    B(E)^* P + P B(E) - 2 s P >= 0.
The realification is symmetric and affine in E. Convexity covers interior
points, conjugation covers negative E, and evaluation on each eigenvector
proves Re eigenvalue >= s. These tests include marginal equality.

The similarity is not used for response. Inverting in the physical basis
gives a diagonal scalar channel response times U^t. Each nonflat scalar
tridiagonal determinant is (-i)^L D_L, with D_0=1, D_1=mu_j,
D_L=mu_j D_(L-1)+ab v_j^2 D_(L-2). Cofactors give end responses of moduli
(av_j)^(L-1)/D_L and (bv_j)^(L-1)/D_L. The first dominates. The two
characteristic roots are real, nonzero and of opposite sign. The positive
one has strictly larger modulus since mu_j>0, and its coefficient is
nonzero by the initial data. Thus the response exponent is -log r_j
where r_j is the unique positive zero of av_j r^2 - mu_j r - bv_j.
The winding test selects exactly one r_j<1. Other channels decay or are
flat, so the limit of log(G_L)/L is -log r_j for that selected channel.
The scalar comparison root is the positive zero of
(1+q+s) r^2 - 2s r - (1-q-s) by #298. Its being strictly below lo is
checked without square roots or logs. This certifies counterexample
witnesses only and makes no claim of optimizing over d.
"""
from fractions import Fraction as F
import re, json, sys

def need(c,msg):
    if not c: raise ValueError(msg)
def rat(x,large=False):
    m=2500 if large else 20
    need((type(x) is int and len(str(abs(x)))<=m) or
         (type(x) is str and re.fullmatch(r'-?[0-9]{1,%d}(/[1-9][0-9]{0,%d})?'%(m,m-1),x)),'rational')
    y=F(x)
    if large:need(max(abs(y.numerator).bit_length(),y.denominator.bit_length())<=8192,'G size')
    return y
def vec(v,n):
    need(type(v) is list and len(v)==n,'dimension')
    return v
def matrix(u,n):return [list(map(rat,vec(v,n))) for v in vec(u,n)]
def tr(a):return [list(x) for x in zip(*a)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mul(a,b):return [[dot(x,y) for y in tr(b)] for x in a]

def psd(m,strict=False):
    need(m==tr(m),'symmetry')
    while m:
        a=m[0][0]
        need(a>0 if strict else a>=0,'negative or singular pivot')
        if not a:
            need(not any(m[0]),'nonzero coupling to zero diagonal')
            m=[row[1:] for row in m[1:]]
        else:
            m=[[x-row[0]*y/a for x,y in zip(row[1:],m[0][1:])] for row in m[1:]]

def lyap(P,U,v,mu,s,lo,hi):
    psd(P,True)
    n=range(len(P))
    C=mul(P,U)
    R=[[C[i][j]*mu[j]+C[j][i]*mu[i]-2*s*P[i][j] for j in n] for i in n]
    K=[[C[i][j]*v[j]-C[j][i]*v[i] for j in n] for i in n]
    for z in [lo,hi]:
        psd([R[i]+[-z*t for t in K[i]] for i in n]+
            [[z*t for t in K[i]]+R[i] for i in n])

def response(a,b,v,m,L):
    u,w=1,m
    for j in range(2,L+1):u,w=w,m*w+a*b*v*v*u
    return (a*v)**(L-1)/w

def verify(c):
    need(type(c) is dict and set(c)==set('q s a b v mu U root lyapunov L G'.split()),'keys')
    q,s,a,b=[rat(c[k]) for k in 'qsab']
    need(0<s<1-q and 0<q<1 and a>b>0,'parameter range')
    need(type(c['v']) is list and 2<=len(c['v'])<=8,'mode count')
    v=list(map(rat,c['v']))
    d=len(v)
    mu=list(map(rat,vec(c['mu'],d)))
    need(min(v)>=0 and min(mu)>0 and (a+b)*max(v)<=1,'hopping')
    U=matrix(c['U'],d)
    need(mul(tr(U),U)==[[int(i==j) for j in range(d)] for i in range(d)],'orthogonality')
    gaps=[(a-b)*t-m for t,m in zip(v,mu)]
    gap=min(map(abs,gaps))
    need(gap>=q,'bulk gap')
    indices=[i for i,g in enumerate(gaps) if g>0]
    need(len(indices)==1,'winding')
    j=indices[0]
    L=c['L']
    need(type(L) is int and 2<=L<=256,'length')
    G=max(response(a,b,t,m,L) for t,m in zip(v,mu))
    need(rat(c['G'],True)==G,'finite response')
    x,y=map(rat,vec(c['root'],2))
    f=lambda r:a*v[j]*r*r-mu[j]*r-b*v[j]
    need(0<x<=y<1 and f(x)<=0<=f(y),'root bracket')
    need((1+q+s)*x*x-2*s*x-(1-q-s)>0,'scalar comparison')
    cuts=c['lyapunov']
    need(type(cuts) is list and 1<=len(cuts)<=16,'interval count')
    lo=F(0)
    for pair in cuts:
        e,p=vec(pair,2)
        hi=rat(e)
        need(hi>lo,'endpoint order')
        lyap(matrix(p,d),U,v,mu,s,lo,hi)
        lo=hi
    need(lo*lo>=4*a*b,'missing energies')
    return dict(valid=True,d=d,bulk_gap=str(gap),winding=1,margin=str(s),
        exp_minus_alpha=[str(x),str(y)],below_scalar=True,length=L,G=str(G))

def example(d=3):
    U=[['3/5','-4/5'],['4/5','3/5']]
    P=[[1,'4/3'],['4/3',3]]
    if d==3:
        # Orthogonal mixing of channels 2 and 3 by a rational rotation.
        t=100
        c,h=F(t*t-1,t*t+1),F(2*t,t*t+1)
        U=[row+[0] for row in matrix(U,2)]+[[0,0,1]]
        U=[[str(x) for x in row] for row in mul(U,[[1,0,0],[0,c,-h],[0,h,c]])]
        P=[row+[0] for row in P]+[[0,0,1]]
    return dict(q='1/2',s='1/4',a='17/20',b='3/20',v=[1,0] if d==2 else [1,'1/3','1/2'],
            mu=['1/5',128,1][:d],U=U,root=['5538940286/10000000000','5538940287/10000000000'],
            lyapunov=[['2/5',P],['3/4',P]],L=2,G='340/67')

def tests():
    a=example()
    p=a['lyapunov'][0][1]
    for c in [a,example(2),dict(a,lyapunov=[[1,p]])]:
        print(verify(c))
    # Direct determinant recurrence controls for L=3 with D3=m^3+2*m*a*b.
    v=F(17,20)**2/(F(1,5)**3+2*F(1,5)*F(17,20)*F(3,20))
    print(verify(dict(a,L=3,G=str(v))))
    psd([[F(1),F(1)],[F(1),F(1)]])
    try:psd([[0,1],[1,1]])
    except ValueError:pass
    else:raise ValueError('missed bad zero pivot')
    bad=[dict(a,q='500001/1000000'),dict(a,mu=['1/5',128,1],s='2/5'),
         dict(a,lyapunov=[['7/10',p]]),dict(a,lyapunov=[[1,[[1,0,0],[0,1,0],[0,0,1]]]]),
         dict(a,lyapunov=[[1,[[0]*3]*3]]),dict(a,lyapunov=[[1,p],['3/4',p]]),
         dict(a,G=5),dict(a,G='340000000001/67000000000'),dict(a,U=[[1]*3]*3),
         dict(a,root=['55/100','55389/100000']),dict(a,root=['54/100','56/100']),
         dict(a,b='151/1000'),dict(a,mu=[2,128,1]),dict(a,L=True),dict(a,h=0)]
    for c in bad:
        try:verify(c)
        except ValueError as e:print('reject',e)
        else:raise ValueError('false acceptance')
    print('PASS 4 positives, two PSD controls,',len(bad),'negatives')
def unique(p):
    d=dict(p)
    need(len(p)==len(d),'duplicate key')
    return d
if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'pass --example, --self-test or JSON file')
        a=sys.argv[1]
        if a=='--self-test':tests()
        elif a=='--example':print(json.dumps(example()))
        else:
            with open(a,'rb') as f:data=f.read(65537)
            need(len(data)<=65536,'size')
            print(json.dumps(verify(json.loads(data,object_pairs_hook=unique))))
    except (ValueError,TypeError,OverflowError,OSError,RecursionError) as e:
        print(json.dumps(dict(valid=False,error=str(e)[:180])))
        sys.exit(1)
