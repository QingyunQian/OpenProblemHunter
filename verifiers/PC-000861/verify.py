"""Dual certificates excluding bipartite mixed-state LOCC, PC-861.

Python 3.10+, standard library, offline. Run python3 verify.py --example >
dual.json then python3 verify.py dual.json. Run python3 verify.py --self-test
for regressions including a non-real mixed-state pair.

JSON contains input and output, the respective local dimension pairs
[Alice, Bob], then five dense Hermitian matrices. Write m and n for the
respective joint dimensions. rho and A have size m, sigma and B have size n,
Q has size m*n in input-A, input-B, output-A, output-B order, last index
fastest. Each entry is an integer, a string "numerator/denominator", or a
[real,imaginary] pair in those formats. m*n <= 64, input <= 2 MB.

For a deterministic LOCC channel the unnormalized input-first Choi matrix
J is positive, has Tr_out J = I and is PPT across Alice versus Bob. Indeed,
product Kraus operators give a sum of positive products across this cut and
the same constraints hold in the closure. Let G transpose both Bob factors.
The submitted dual witness must satisfy

  Q >= 0,   E = A tensor I - transpose(rho) tensor B - G(Q) >= 0,
  Tr(B sigma) > Tr(A).

If the transformation existed, Tr(A) - Tr(B sigma) = Tr(E J) + Tr(Q G(J))
would be nonnegative. Thus acceptance excludes even a PPT Choi map, and
therefore excludes deterministic LOCC. Failure has no converse. No claim of
a full characterization. All PSD tests use exact Hermitian Schur complements.
A zero diagonal pivot must have zero row, as follows from two-by-two minors.

https://openrsi.foundation/openrsi-physics/#commons/p/PC-861
PPT relaxation background https://arxiv.org/abs/quant-ph/0008047
Related special-family results Physics Commons #208 and #411.
Original code for Qingyun Qian with OpenAI Codex. CC BY 4.0.
"""
import json
import re
import sys
from fractions import Fraction as F
from copy import deepcopy

O=(F(0),F(0))
U=(F(1),F(0))


def need(ok,why):
    if not ok:
        raise ValueError(why)


def distinct(pairs):
    d=dict(pairs)
    need(len(d)==len(pairs),'duplicate key')
    return d


def rat(x):
    if type(x) is int and x.bit_length()<=128:
        return F(x)
    need(type(x) is str and re.fullmatch(r'-?[0-9]{1,36}/[1-9][0-9]{0,35}',x),
         'use exact rational components')
    return F(x)


def scalar(x):
    if type(x) is list:
        need(len(x)==2,'complex pair')
        return rat(x[0]),rat(x[1])
    return rat(x),F(0)


def mat(n,fn):
    return [[fn(i,j) for j in range(n)] for i in range(n)]


def eye(n):
    return mat(n,lambda i,j:U if i==j else O)


def scale(c,x):
    return c*x[0],c*x[1]


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def sub(x,y):
    return x[0]-y[0],x[1]-y[1]


def mul(x,y):
    return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def conj(x):
    return x[0],-x[1]


def read(raw,n):
    need(type(raw) is list and len(raw)==n and
         all(type(r) is list and len(r)==n for r in raw),'matrix dimensions')
    H=mat(n,lambda i,j: scalar(raw[i][j]))
    need(all(H[i][j]==conj(H[j][i]) for i in range(n) for j in range(i+1)),
         'matrix must be Hermitian')
    return H


def psd(H,name):
    T=[row[:] for row in H]
    n=len(T)
    for i in range(n):
        a=T[i][i][0]
        need(a>=0,name+' negative pivot')
        nz=[j for j in range(i+1,n) if T[i][j]!=O]
        need(a or not nz,name+' off-diagonal next to zero pivot')
        for j in nz:
            for k in nz:
                T[j][k]=sub(T[j][k],scale(1/a,mul(T[j][i],T[i][k])))


def kron(H,K):
    n=len(K)
    return mat(len(H)*n,lambda i,j:mul(H[i//n][j//n],K[i%n][j%n]))


def trace(H):
    return sum(row[i][0] for i,row in enumerate(H))


def transpose(H):
    return list(zip(*H))


def partial(H,b,d,n):
    # Bob's contribution to a flattened joint index is b_in*n+b_out.
    u=[((i//n)%b)*n + i%d for i in range(len(H))]
    return mat(len(H),lambda i,j:H[i-u[i]+u[j]][j-u[j]+u[i]])


def verify(obj):
    need(type(obj) is dict and set(obj)=={'input','output','rho','sigma','A','B','Q'},
         'fields')
    for t in ('input','output'):
        z=obj[t]
        need(type(z) is list and len(z)==2 and
             all(type(v) is int and 1<=v<=64 for v in z),'local dimensions')
    a,b=obj['input']
    c,d=obj['output']
    m,n=a*b,c*d
    need(m*n<=64,'matrix limit')
    rho,sigma,A,B,Q=[read(obj[k],s) for k,s in
                      [('rho',m),('sigma',n),('A',m),('B',n),('Q',m*n)]]
    need(trace(rho)==trace(sigma)==1,'state trace')
    for K,t in [(rho,'source'),(sigma,'target'),(Q,'Q')]:
        psd(K,t)
    W=kron(A,eye(n))
    V=kron(transpose(rho),B)
    R=partial(Q,b,d,n)
    E=mat(m*n,lambda i,j:sub(sub(W[i][j],V[i][j]),R[i][j]))
    psd(E,'dual residual')
    value=sum(mul(B[i][j],sigma[j][i])[0] for i in range(n) for j in range(n))
    t=trace(A)
    need(value>t,'no strict separation')
    return dict(valid=True,excluded='deterministic LOCC',target_value=str(value),
                ppt_upper_bound=str(t),gap=str(value-t))


def dump(H):
    def rational(x):
        return str(x) if x.denominator!=1 else int(x)
    return [[rational(a) if not b else [rational(a),rational(b)] for a,b in r] for r in H]


def example(complex_phase=True,rectangular=False,slack=F(0)):
    # Bell phase i or 1. rho_p = p |Bell><Bell| + (1-p) I/4.
    # S = sign of the partial transpose for p > 1/3.
    S=eye(4)
    S[1][1]=S[2][2]=O
    S[1][2]=(F(0),F(-1)) if complex_phase else U
    S[2][1]=conj(S[1][2])
    I=eye(4)
    def combine(x,y):
        return mat(4,lambda i,j:add(scale(x,I[i][j]),scale(y,S[i][j])))
    def pt(T):
        return partial(T,1,2,4)
    B=pt(S)
    sigma=pt(combine(F(1,16),F(3,8)))
    if rectangular:
        dims=[2,3]
        rho=mat(6,lambda i,j:scale(F(1,6),U) if i==j else O)
        A=rho
        Q=kron(rho,combine(1,-1))
    else:
        dims=[2,2]
        H=combine(F(1,8),F(1,4))
        R=combine(F(1,4),F(1,8))  # absolute value of H
        rho=pt(H)
        A=transpose(pt(R))
        T=kron(transpose(R),I)
        V=kron(transpose(H),S)
        Q=mat(16,lambda i,j:sub(T[i][j],V[i][j]))
    A=mat(len(A),lambda i,j:add(A[i][j],(slack,F(0))) if i==j else A[i][j])
    return dict(input=dims,output=[2,2],rho=dump(rho),sigma=dump(sigma),
                A=dump(A),B=dump(B),Q=dump(Q))


def selftest():
    h=example()
    for q,gap in [(h,'3/8'),(example(False),'3/8'),(example(rectangular=True),'5/8'),
                  (example(slack=F(1,32)),'1/4')]:
        r=verify(q)
        print(json.dumps(r))
        need(r['gap']==gap,'dual gap')
    # Residual can be indefinite despite passing a scalar-objective test.
    noQ=dict(h,Q=[[0]*16 for _ in range(16)])
    negativeQ=deepcopy(h)
    negativeQ['Q'][0][0]=-1
    wrong=deepcopy(h)
    wrong['A']=list(map(list,zip(*h['A'])))
    tiny=deepcopy(h)
    tiny['A'][0][0]='374999999999999999999/1000000000000000000000'
    nonstate=deepcopy(h)
    nonstate['rho'][0][3]=nonstate['rho'][3][0]=1
    nonherm=deepcopy(h)
    nonherm['B'][3][0]=1
    bad=[noQ,negativeQ,wrong,tiny,nonstate,nonherm,dict(h,sigma=h['rho']),
         example(slack=F(3,32)),dict(h,input=[True,4]),dict(h,Q=h['A']),
         dict(h,gap=100),dict(h,output=[4,1])]
    for q in bad:
        try:
            verify(q)
        except ValueError:
            continue
        raise RuntimeError('accepted invalid certificate')
    print('4 positive cases and 12 rejections passed')


if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'pass --example, --self-test or JSON file')
        arg=sys.argv[1]
        if arg=='--self-test':
            selftest()
        elif arg=='--example':
            print(json.dumps(example()))
        else:
            with open(arg,'rb') as f:
                raw=f.read(2000001)
            need(len(raw)<=2000000,'size')
            print(json.dumps(verify(json.loads(raw,object_pairs_hook=distinct))))
    except (ValueError,OSError,RecursionError,TypeError) as exc:
        print(json.dumps(dict(valid=False,reason=str(exc)[:240])))
        sys.exit(1)

# Public verification notes for PC-861
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# For the unnormalized input-first Choi convention, let G transpose both Bob factors. Check that Q and E = A ⊗ I − transpose(rho) ⊗ B − G(Q) are positive semidefinite. A converting LOCC channel would give a positive J with G(J) positive and Tr_out J = I. Then Tr(A) − Tr(B sigma) = Tr(E J) + Tr(Q G(J)) ≥ 0. The checker requires the strict reverse inequality. It independently checks Hermiticity and state validity, using exact Gaussian-rational Schur complements including singular pivots.
#
# Two noisy Bell-state phase choices give gap 3/8. A 2 × 3 input with 2 × 2 output gives 5/8. A nonzero residual gives 1/4. Twelve negative tests include a false transpose convention, a 10^-21 negative residual pivot, a nonphysical input, an identity conversion, and a saturated dual gap.
#
# Development log (selected dated public events, excluding personal data)
#
# Public development log. UTC, 2026-12-16. Prepared with OpenAI Codex.
# 08:14:43Z   Python 3, json.load on the public commons_founding.json and commons_contributions.json snapshots. Read PC-861, statement and related accepted results.
# Deterministic LOCC conversion between bipartite mixed states verification = expert
# 2026-12-16T08:14:56+00:00 GitHub search, repo:OpenRSI-Foundation/physics-commons is:issue "PC-861" in:title
# [['https://github.com/OpenRSI-Foundation/physics-commons/issues/411', '[PC-861] Solution: an exact decision and local protocol for equal-negativity conversion to cycle-supported states'], ['https://github.com/OpenRSI-Foundation/physics-commons/issues/208', '[PC-861] Solution: A finite equal-negativity LOCC test and sharp six-to-three-level compression']]
# Wed Dec 16 08:20:53 UTC 2026
# Set unnormalized input-first Choi convention. Test A tensor I - rho^T tensor B = E + partial_transpose(Q), E and Q positive. Check simple isotropic regression fractions.
# 1/2 symmetric 3/8 antisymmetric -1/8 trace norm 5/4
# 3/4 symmetric 7/16 antisymmetric -5/16 trace norm 13/8
# Wed Dec 16 08:21:51 UTC 2026
# Checked background arXiv:quant-ph/0008047. Wrote verify.py. python3 verify.py --self-test
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "5/4", "gap": "3/8"}
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "5/4", "gap": "3/8"}
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "1", "gap": "5/8"}
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "11/8", "gap": "1/4"}
# 4 positive cases and 12 rejections passed
# Wed Dec 16 08:22:13 UTC 2026
# python3 verify.py --example > example.json && python3 verify.py example.json
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "5/4", "gap": "3/8"}
# Independent NumPy tensor-permutation check for partial transpose on 4 ordered asymmetric shapes
# all partial transpose checks pass
# 3b7156afca5b8be27ad911142ef2dfeac7b734b20fdfade9c469f16b2c8ff021  verify.py
#
# Independent rerun of packaged self-test before posting
#
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "5/4", "gap": "3/8"}
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "5/4", "gap": "3/8"}
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "1", "gap": "5/8"}
# {"valid": true, "excluded": "deterministic LOCC", "target_value": "13/8", "ppt_upper_bound": "11/8", "gap": "1/4"}
# 4 positive cases and 12 rejections passed
