"""Independent-copy local orthogonality (LO) certificates for PC-345.

Run python3 verify.py --self-test, or python3 verify.py --example > box.json
then python3 verify.py box.json. Standard library, Python 3.10+, offline.

A JSON document contains exactly these entries
  settings, outcomes   per-party alphabet sizes (positive integer lists)
  table                P[a|x] as table[x][a]. Indices flatten the settings
                       and outcomes separately, last party fastest, starting
                       at zero. Values are integers or strings "n/d".
  copies               integer k between 1 and 16
  events               [[x_tuple,a_tuple], ...] with all indices zero-based.
                       Each tuple concatenates parties copy by copy.
Limits are 12 parties, 200000 probability entries, 256 events, 4 MB.

The marginal for all but one observer is checked independent of the omitted
setting, for every observer. Iterated marginalization gives all no-signalling
conditions. Two events conflict if one observer in one copy uses the same
setting with different outcomes. The sum of probabilities for a pairwise
conflicting family is at most one in any commuting projective model: each
event corresponds to a product of projections, and the two orthogonal
same-setting factors can be made adjacent by cross-party commutation. For
multiple copies use the tensor product of the putative realization. Thus a
strict violation rules out Q_qc for the submitted table and hence the smaller
sets. This is a one-sided test only. It establishes no sufficiency of LO.

Fritz et al., https://arxiv.org/abs/1210.3018
https://openrsi.foundation/openrsi-physics/#commons/p/PC-345
Original code for Qingyun Qian with OpenAI Codex. CC BY 4.0.
"""
import json
import re
import sys
from copy import deepcopy
from fractions import Fraction as F
from math import prod


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def distinct(pairs):
    d=dict(pairs)
    need(len(d)==len(pairs),'duplicate key')
    return d


def whole(v,n):
    need(type(v) is int and 0<v<=n,'positive integer outside range')
    return v


def prob(q):
    if type(q) is int:
        need(q in (0,1),'invalid probability')
        return F(q)
    need(type(q) is str and re.fullmatch(r'[0-9]{1,32}/[1-9][0-9]{0,31}',q),
         'use nonnegative rational probabilities')
    p=F(q)
    need(p<=1,'probability exceeds one')
    return p


def index(t,radices):
    z=0
    for i,n in zip(t,radices,strict=True):
        need(type(i) is int and 0<=i<n,'invalid event index')
        z=z*n+i
    return z


def model(X,A,table):
    need(type(X) is type(A) is list and 2<=len(X)==len(A)<=12,'scenario')
    n,m=[prod(whole(q,200000) for q in s) for s in (X,A)]
    need(n*m<=200000 and type(table) is list and len(table)==n,'table size')
    P=[]
    for row in table:
        need(type(row) is list and len(row)==m,'outcome count')
        v=list(map(prob,row))
        need(sum(v)==1,'row normalization')
        P.append(v)
    for j in range(len(X)):
        sx,sa=prod(X[j+1:]),prod(A[j+1:])
        for x in range(n):
            setting=(x//sx)%X[j]
            if not setting:
                continue
            ref=x-setting*sx
            for a in range(m):
                if (a//sa)%A[j]:
                    continue
                total=sum(P[x][a+b*sa]-P[ref][a+b*sa] for b in range(A[j]))
                need(total==0,'signalling marginal')
    return P


def verify(d):
    need(type(d) is dict and set(d)=={'settings','outcomes','table','copies','events'},
         'unexpected fields')
    X,A,E=d['settings'],d['outcomes'],d['events']
    k=whole(d['copies'],16)
    P=model(X,A,d['table'])
    n=len(X)
    need(type(E) is list and 2<=len(E)<=256,'clique size')
    s=F(0)
    for i,event in enumerate(E):
        need(type(event) is list and len(event)==2,'event format')
        x,a=event
        need(type(x) is type(a) is list and len(x)==len(a)==k*n,'event dimensions')
        s+=prod(P[index(x[t:t+n],X)][index(a[t:t+n],A)]
                for t in range(0,n*k,n))
        for y,b in E[:i]:
            need(any(u==v and h!=j for u,v,h,j in zip(x,y,a,b)),
                 'events lack a local conflict')
    need(s>1,'no strict LO violation')
    return dict(valid=True, excluded='Q_qc', copies=k, events=len(E),
                probability_sum=str(s), excess=str(s-1))


def example():
    # Five-event activation for the PR box. Clique found by enumeration.
    T=[['1/2',0,0,'1/2'] for _ in range(3)]+[[0,'1/2','1/2',0]]
    C=[[[1,1,1,1],[1,0,1,0]], [[1,1,1,0],[0,1,1,1]],
       [[1,0,0,1],[1,1,1,1]], [[0,1,0,0],[1,1,0,0]],
       [[0,0,1,1],[0,0,0,1]]]
    return dict(settings=[2,2],outcomes=[2,2],table=T,copies=2,events=C)


def gyni():
    rows=['10000011','10000011','10000110','10000110',
          '10100001','10010010','10100100','01101000']
    T=[[a+'/3' for a in row] for row in rows]
    E=[[x,x[1:]+x[:1]] for x in ([0,0,0],[0,1,1],[1,0,1],[1,1,0])]
    return dict(settings=[2]*3,outcomes=[2]*3,table=T,copies=1,events=E)


def selftest():
    d,g=example(),gyni()
    for q,expected in [(d,'5/4'),(g,'4/3')]:
        r=verify(q)
        need(r['probability_sum']==expected,'wrong sum')
        print(json.dumps(r))
    # Embed a binary box into one with unequal output alphabets.
    r=verify(dict(d,outcomes=[2,3],table=[p[:2]+[0]+p[2:]+[0] for p in d['table']]))
    need(r['probability_sum']=='5/4','mixed radix')
    sig=deepcopy(g)
    # Preserve all one-party marginals but change a pair marginal.
    sig['table'][0]=[a+'/3' for a in '01000020']
    try:
        verify(sig)
    except ValueError as e:
        need(str(e)=='signalling marginal','joint signalling')
    else:
        raise RuntimeError('missed signalling')
    invalid=deepcopy(d)
    invalid['events'][0][1][-1]=-1
    bad=[dict(d,events=d['events'][:4]), dict(d,events=[d['events'][0]]*5),
         invalid,dict(d,copies=True),dict(d,table=[['1/4']*4]*4),
         dict(d,table=[[1,1,-1,0]]*4), dict(d,table=[[0,0,0,0]]*4),
         dict(d,table=[[0.5,0,0,0.5]]*4), dict(g,claimed_sum=2)]
    for v in bad:
        try:
            verify(v)
        except ValueError:
            continue
        raise RuntimeError('accepted invalid certificate')
    print('3 positive tests and 10 rejections passed')


if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'pass --example, --self-test or a JSON file')
        arg=sys.argv[1]
        if arg=='--self-test':
            selftest()
        elif arg=='--example':
            print(json.dumps(example()))
        else:
            with open(arg,'rb') as f:
                raw=f.read(4000001)
            need(len(raw)<=4000000,'file size')
            print(json.dumps(verify(json.loads(raw,object_pairs_hook=distinct))))
    except (ValueError,TypeError,OSError,RecursionError) as e:
        print(json.dumps(dict(valid=False,reason=str(e)[:160])))
        sys.exit(1)

# Public verification notes for PC-345
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# For each observer and each setting change, the full marginal on all other observers is compared exactly. Each submitted event probability is recomputed by multiplying the entries for its copies. Two events must disagree in output for the same local input at some party in some copy. Their commuting-projector event operators are then orthogonal, so a clique sum strictly above one contradicts even a commuting realization. The product of putative realizations would realize the independent copies.
#
# A five-event witness found by enumeration on two PR boxes gives 5/4. A three-party GYNI example gives 4/3. A heterogeneous-alphabet embedding also passes. Ten rejection tests include a signalling pair marginal invisible to all one-party marginals, duplicate events, exact saturation at one and a uniform table.
#
# Development log (selected dated public events, excluding personal data)
#
# Public development log. UTC, 2026-12-16. Prepared with OpenAI Codex.
# 08:14:43Z   Python 3, json.load on the public commons_founding.json and commons_contributions.json snapshots. Read PC-345, statement and related accepted results.
# Physical principles characterizing quantum Bell correlations verification = expert
# 2026-12-16T08:14:56+00:00 GitHub search, repo:OpenRSI-Foundation/physics-commons is:issue "PC-345" in:title
# []
# Wed Dec 16 08:17:40 UTC 2026
# Enumerate PR support for two copies, search for a 5-clique on 64 events by recursive intersection
# [((1, 1, 1, 1), (1, 0, 1, 0)), ((1, 1, 1, 0), (0, 1, 1, 1)), ((1, 0, 0, 1), (1, 1, 1, 1)), ((0, 1, 0, 0), (1, 1, 0, 0)), ((0, 0, 1, 1), (0, 0, 0, 1))]
# Wed Dec 16 08:17:49 UTC 2026
# Exploratory scipy.optimize.linprog for tripartite GYNI. Checked no-signalling across each omitted party.
# -1.3333333333333333 [[1 0 0 0 0 0 1 1]
#  [1 0 0 0 0 0 1 1]
#  [1 0 0 0 0 1 1 0]
#  [1 0 0 0 0 1 1 0]
#  [1 0 1 0 0 0 0 1]
#  [1 0 0 1 0 0 1 0]
#  [1 0 1 0 0 1 0 0]
#  [0 1 1 0 1 0 0 0]]
# Wed Dec 16 08:18:33 UTC 2026
# Checked https://arxiv.org/abs/1210.3018 (Fritz et al.). Wrote verify.py. python3 verify.py --self-test
# {"valid": true, "excluded": "Q_qc", "copies": 2, "events": 5, "probability_sum": "5/4", "excess": "1/4"}
# {"valid": true, "excluded": "Q_qc", "copies": 1, "events": 4, "probability_sum": "4/3", "excess": "1/3"}
# 3 positive tests and 10 rejections passed
# Wed Dec 16 08:18:46 UTC 2026
# python3 verify.py --example > example.json && python3 verify.py example.json
# {"valid": true, "excluded": "Q_qc", "copies": 2, "events": 5, "probability_sum": "5/4", "excess": "1/4"}
# 5c4c15da658ad174a858bb7838081ca17e64879004f1651b9463cbb9c010000d  verify.py
#
# Independent rerun of packaged self-test before posting
#
# {"valid": true, "excluded": "Q_qc", "copies": 2, "events": 5, "probability_sum": "5/4", "excess": "1/4"}
# {"valid": true, "excluded": "Q_qc", "copies": 1, "events": 4, "probability_sum": "4/3", "excess": "1/3"}
# 3 positive tests and 10 rejections passed
