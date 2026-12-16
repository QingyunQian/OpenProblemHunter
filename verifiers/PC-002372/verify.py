"""Exact adaptive finite-round pure-state LOCC certificates for PC-2372.

Python 3.10+, no dependencies. Use python3 verify.py --example > protocol.json
then python3 verify.py protocol.json. More cases in python3 verify.py --self-test.

Input is a JSON object with dimensions (one positive integer per party),
source and target (nonzero amplitude arrays, last party fastest, need not be
normalized), and tree. A real number is an integer or "numerator/denominator"
with positive denominator, a complex number is a real or [real,imaginary].
A leaf is null. Each internal node contains exactly party (zero-based index)
and outcomes. Each outcome has exactly weight (positive rational), map (a
rectangular complex matrix, rows are output indices), and next (a subtree).
The local Kraus operator is sqrt(weight) times map. The classical outcome
selects the subtree. Branch-dependent dimension changes are permitted.
Each reachable leaf must end in the initial local dimensions and on the
target ray. Zero vectors represent impossible branches. They require no
output test. Every submitted instrument is checked even on unreachable paths.

The local completeness equalities imply trace preservation. Summing
over all leaves preserves the input norm, so exact proportionality on every
nonzero branch proves probability-one conversion. Ray and completeness checks
use Gaussian rationals. Propagation omits positive scalar factors and keeps
the product of the squared factors separately to audit total probability.
Acceptance proves existence for the supplied pair, without a minimal-depth
claim. Failure rejects only this certificate. This does not decide general
LOCC. Limits are 3 to 10 parties, local dimensions <=16, joint dimension
<=1024, 2048 nodes, depth <=64, 2 MB.

https://openrsi.foundation/openrsi-physics/#commons/p/PC-2372
Background https://arxiv.org/abs/1711.11056 and Physics Commons #351.
Original implementation for Qingyun Qian with OpenAI Codex. CC BY 4.0.
"""
import json
import sys
import re
from copy import deepcopy
from fractions import Fraction as Q
from math import prod

ZERO=(Q(0),Q(0))
ONE=(Q(1),Q(0))


def need(ok,why):
    if not ok:
        raise ValueError(why)


def distinct(pairs):
    d=dict(pairs)
    need(len(d)==len(pairs),'duplicate key')
    return d


def keys(d,*names):
    need(type(d) is dict and set(d)==set(names),'missing or extra keys')


def rat(x):
    if type(x) is int and x.bit_length()<=160:
        return Q(x)
    need(type(x) is str and re.fullmatch(r'-?[0-9]{1,44}/[1-9][0-9]{0,43}',x),
         'use integers or rational strings')
    return Q(x)


def scalar(x):
    if type(x) is list:
        need(len(x)==2,'complex format')
        return rat(x[0]),rat(x[1])
    return rat(x),Q(0)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def mul(x,y):
    return x[0]*y[0]-x[1]*y[1],x[1]*y[0]+x[0]*y[1]


def mag(v):
    return sum(a*a+b*b for a,b in v)


def vec(a,n):
    need(type(a) is list and len(a)==n,'vector dimension')
    return list(map(scalar,a))


def apply(v,shape,j,M):
    # Split the flat index into prefix, local index and suffix.
    tail,dim=prod(shape[j+1:]),shape[j]
    w=[]
    for off in range(0,len(v),tail*dim):
        for row in M:
            for s in range(tail):
                z=ZERO
                for i,c in enumerate(row):
                    z=add(z,mul(c,v[off+i*tail+s]))
                w.append(z)
    return w


def verify(d):
    keys(d,'dimensions','source','target','tree')
    dims=d['dimensions']
    need(type(dims) is list and 3<=len(dims)<=10 and
         all(type(n) is int and 1<=n<=16 for n in dims) and prod(dims)<=1024,
         'dimensions')
    src,tgt=[vec(d[t],prod(dims)) for t in ('source','target')]
    init=mag(src)
    need(init and mag(tgt),'zero ray')
    pivot=next(i for i,v in enumerate(tgt) if v!=ZERO)
    nodes=depth=live=dead=0
    mass=Q(0)

    def descend(v,shape,node,level,scale):
        nonlocal nodes,depth,live,dead,mass
        nodes+=1
        need(nodes<=2048 and level<=64,'protocol too large')
        depth=max(depth,level)
        if node is None:
            n=mag(v)
            if not n:
                dead+=1
                return
            need(shape==dims,'terminal local spaces')
            need(all(mul(x,tgt[pivot])==mul(y,v[pivot]) for x,y in zip(v,tgt)),
                 'nonzero leaf misses target ray')
            live+=1
            mass+=scale*n
            return
        keys(node,'party','outcomes')
        j,branches=node['party'],node['outcomes']
        need(type(j) is int and 0<=j<len(shape),'party')
        need(type(branches) is list and 1<=len(branches)<=2048,'outcomes')
        dim=shape[j]
        effect=[[ZERO for _ in range(dim)] for _ in range(dim)]
        prepared=[]
        for e in branches:
            keys(e,'weight','map','next')
            w,rows=rat(e['weight']),e['map']
            need(w>0 and type(rows) is list and 1<=len(rows)<=16,'Kraus data')
            out=shape.copy()
            out[j]=len(rows)
            need(prod(out)<=1024,'intermediate dimension')
            M=[vec(r,dim) for r in rows]
            for r in M:
                for i,(a,b) in enumerate(r):
                    for k,z in enumerate(r):
                        effect[i][k]=add(effect[i][k],mul((w*a,-w*b),z))
            prepared.append((w,M,out,e['next']))
        need(all(effect[i][k]==(ONE if i==k else ZERO)
                 for i in range(dim) for k in range(dim)), 'incomplete instrument')
        for w,M,out,child in prepared:
            descend(apply(v,shape,j,M),out,child,level+1,scale*w)

    descend(src,dims,d['tree'],0,Q(1))
    need(mass==init and live,'probability conservation')
    return dict(valid=True,protocol_depth=depth,nonzero_leaves=live,
                impossible_leaves=dead,target_probability=str(mass/init))


def step(j,*es):
    return dict(party=j,outcomes=[dict(weight=w,map=m,next=t) for w,m,t in es])


GHZ=[1,0,0,0,0,0,0,1]
X=[[0,1],[1,0]]
Z=[[1,0],[0,-1]]


def example():
    # Measure the first qubit in X and reset, correct the phase on B.
    return dict(dimensions=[2]*3,source=GHZ,target=[1,0,0,1,0,0,0,0],
                tree=step(0,('1/2',[[1,1],[0,0]],None),
                            ('1/2',[[1,-1],[0,0]],step(1,(1,Z,None)))))


def selftest():
    d=example()
    u=[0,2]
    flip=None
    for j in (2,1,0):
        flip=step(j,(1,X,flip))
    f=dict(d,target=[1,0,0,0,0,0,0,u],
           tree=step(0,('1/5',[[1,0],[0,u]],None),('1/5',[[u,0],[0,1]],flip)))
    h=step(1,(1,[[1,0,0],[0,1,0]],None),(1,[[0,0,1],[0,0,0]],None))
    g=dict(d,target=GHZ,tree=step(1,(1,[[1,0],[0,1],[0,0]],h)))
    for case,expected in [(d,(2,2,0)),(f,(4,2,0)),(g,(2,1,1))]:
        v=verify(case)
        print(json.dumps(v))
        need((v['protocol_depth'],v['nonzero_leaves'],v['impossible_leaves'])==expected,
             'branch accounting')
    wrong=deepcopy(d)
    wrong['tree']['outcomes'][1]['next']=None
    same=deepcopy(d)
    same['tree']['outcomes'][1]['map'][0][1]=1
    miss=deepcopy(d)
    miss['tree']['outcomes'].pop()
    pos=deepcopy(f)
    pos['tree']['outcomes'][0]['weight']='20000000000000000001/100000000000000000000'
    minus=deepcopy(d)
    minus['tree']['outcomes'][0]['weight']='-1/2'
    # Column norms both one, but columns have nonzero imaginary overlap.
    overlap=dict(d,tree=step(0,(1,[[1,[0,1]],[0,0]],None)))
    bad=[wrong,same,miss,pos,minus,overlap,dict(d,target=[0]*8),dict(d,source=[0]*8),
         dict(d,dimensions=[True,2,2]),dict(d,tree=None),dict(d,tree=step(-1,(1,X,None))),
         dict(d,target=[1.0]*8),dict(d,tree=step(0,(1,[[1,0],[0,1],[0,0]],None)))]
    for case in bad:
        try:
            verify(case)
        except ValueError:
            continue
        raise RuntimeError('accepted invalid protocol')
    print('3 conversions and 13 rejection tests passed')


if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'pass --self-test, --example or JSON file')
        arg=sys.argv[1]
        if arg=='--self-test':
            selftest()
        elif arg=='--example':
            print(json.dumps(example()))
        else:
            with open(arg,'rb') as f:
                b=f.read(2000001)
            need(len(b)<=2000000,'size')
            print(json.dumps(verify(json.loads(b,object_pairs_hook=distinct))))
    except (ValueError,TypeError,OSError,RecursionError) as exc:
        print(json.dumps(dict(valid=False,reason=str(exc)[:200])))
        sys.exit(1)

# Public verification notes for PC-2372
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Each local Kraus map is a Gaussian-rational matrix times a positive rational square root. The complete local effect must equal the identity exactly, including all off-diagonal entries. Propagation tracks unscaled amplitudes and squared scalar factors separately. Every reachable leaf must restore the local dimensions and satisfy the exact target-ray cross products. A final norm audit checks that the summed probability is one.
#
# Three protocols pass, including GHZ to a Bell pair with the first party reset, a four-step adaptive complex-amplitude GHZ conversion, and a qubit-to-qutrit embedding followed by recovery with an impossible branch. Thirteen negative tests include an omitted outcome, dropped feed-forward, imaginary column overlap, a 10^-20 weight perturbation and a dimension mismatch.
#
# Development log (selected dated public events, excluding personal data)
#
# Public development log. UTC, 2026-12-16. Prepared with OpenAI Codex.
# 08:14:43Z   Python 3, json.load on the public commons_founding.json and commons_contributions.json snapshots. Read PC-2372, statement and related accepted results.
# Necessary and sufficient conditions for deterministic LOCC conversion of multipartite pure states verification = expert
# 2026-12-16T08:14:57+00:00 GitHub search, repo:OpenRSI-Foundation/physics-commons is:issue "PC-2372" in:title
# [['https://github.com/OpenRSI-Foundation/physics-commons/issues/351', '[PC-2372] Solution: Exact adaptive LOCC depth and an unbounded hierarchy for pure-state conversions on five parties']]
# Wed Dec 16 08:19:09 UTC 2026
# Planned representation: rational complex Kraus matrices with square-root scalar weights, explicit dimensions for each branch. Checked analytic GHZ branch norms using Python fractions.
# GHZ weighting [Fraction(1, 1), Fraction(1, 1)]
# GHZ X readout [(2, 0), (0, 2)]
# Wed Dec 16 08:20:02 UTC 2026
# Wrote verify.py. python3 verify.py --self-test
# {"valid": true, "protocol_depth": 2, "nonzero_leaves": 2, "impossible_leaves": 0, "target_probability": "1"}
# {"valid": true, "protocol_depth": 4, "nonzero_leaves": 2, "impossible_leaves": 0, "target_probability": "1"}
# {"valid": true, "protocol_depth": 2, "nonzero_leaves": 1, "impossible_leaves": 1, "target_probability": "1"}
# 3 conversions and 13 rejection tests passed
# Wed Dec 16 08:20:22 UTC 2026
# python3 verify.py --example > example.json && python3 verify.py example.json
# {"valid": true, "protocol_depth": 2, "nonzero_leaves": 2, "impossible_leaves": 0, "target_probability": "1"}
# Check local-axis application against independent dense Kronecker products for dimensions (2,3,4,2)
# All four local axes agree
# 211b3ee45b8cdd9e79f2cb9305f01c2b0837ea6f89b6c74359c6bb73a25457e5  verify.py
#
# Independent rerun of packaged self-test before posting
#
# {"valid": true, "protocol_depth": 2, "nonzero_leaves": 2, "impossible_leaves": 0, "target_probability": "1"}
# {"valid": true, "protocol_depth": 4, "nonzero_leaves": 2, "impossible_leaves": 0, "target_probability": "1"}
# {"valid": true, "protocol_depth": 2, "nonzero_leaves": 1, "impossible_leaves": 1, "target_probability": "1"}
# 3 conversions and 13 rejection tests passed
