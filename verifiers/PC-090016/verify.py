"""PC-90016 | Rigorous finite-order, finite-degree ODE exclusion.

Python 3.10+, standard library. Run python verify.py --self-test or
python verify.py certificate.json. Example
{"through":12,"order":1,"degree":2}

This requests a certificate of NONEXISTENCE of a nonzero homogeneous
polynomial-coefficient linear ODE for the specified reduced pressure F
with order <= order and degree in z <= degree (each coefficient).
through is an even integer from 4 to 18, expressing a calculation limit.
order and degree are integers from zero to through. A rejection for
insufficient rank is inconclusive. There is no test for D-finiteness at
unbounded order and degree here.

Proof of the coefficient source
The high-temperature expansion cancels the factors 2 per vertex and
cosh(beta) per edge in the reduced pressure. In an open box the remaining
polynomial enumerates even subgraphs, weighted by z per occupied edge.
In its multivariate formal log every monomial has connected support.
Indeed, restrict the polynomial to edge variables in the support. If the
support is disconnected the polynomial factors by component and the log
splits. Each monomial in the log is a multiset of even subgraphs, hence
crosses each plane separating its support at least twice counting
multiplicity. Its degree is at least twice its total coordinate span.
Thus through degree N it suffices to count connected contributions whose
bounding boxes have side lengths a+b+c <= N/2+3. At fixed N the bulk
log coefficient per site is the sum of the translation classes. Periodic
cubes give the same limit because a cluster of degree <= N lifts uniquely
up to translation for L > 2N. These linked coefficients are the Taylor
coefficients of the high-temperature germ (usual convergent cluster
expansion around zero).

In an open box, a cluster of extents r,s,t occurs with multiplicity
(a-r+1)_+ (b-s+1)_+ (c-t+1)_+. The second backward difference in each
length isolates exact extents. The code applies these three differences
before summing over allowed bounding boxes. Multiplying F by lcm(1,...,N)
would clear all denominators. Instead we reduce modulo 1000000007, a
prime larger than N, so any nonzero minor remains a nonzero rational
minor and gives a rank lower bound over C. Columns are z^j F^(i).
A full-rank prefix rules out all complex coefficient vectors in the box.

Problem https://github.com/OpenRSI-Foundation/physics-commons/issues/5
Finite-lattice expansion background https://arxiv.org/abs/hep-lat/0309158
"""
import json
import sys
from collections import Counter
from itertools import product
from math import prod

P = 1000000007


def even(a,b,c,N):
    # Sweep in x,y,z order. Bit j records pending incoming parity at
    # vertex i+j. Outgoing choices fix the current degree parity forever.
    E = (a-1)*b*c + a*(b-1)*c + a*b*(c-1)
    width = E+1  # all coefficients <= 2^E, hence carry-free packing
    mask = (1 << ((N+1)*width))-1
    table = {0:1}
    for z,y,x in product(range(c),range(b),range(a)):
        choices = [(0,0)]
        for step,ok in ((1,x+1<a),(a,y+1<b),(a*b,z+1<c)):
            if ok:
                choices += [(m | (1 << (step-1)),k+1) for m,k in choices]
        parts = [[(m,k*width) for m,k in choices if k%2 == parity] for parity in (0,1)]
        nxt = {}
        for state,poly in table.items():
            for toggle,shift in parts[state&1]:
                target = (state>>1) ^ toggle
                term = (poly << shift) & mask
                if term:
                    nxt[target] = nxt.get(target,0) + term
        table = nxt
    need(set(table)=={0},'parity sweep did not terminate')
    return [(table[0]>>(j*width)) & ((1<<width)-1) for j in range(N+1)]


def coefficients(N):
    weights = Counter()
    for a,b,c in product(range(1,N//2+2),repeat=3):
        if a+b+c > N//2+3:
            continue
        for da,db,dc in product(range(3),repeat=3):
            lengths = sorted((a-da,b-db,c-dc))
            if lengths[0] >= 1:
                weights[tuple(lengths)] += (-2)**((da==1)+(db==1)+(dc==1))
    # h[z^j] = j [z^j] log(even), obtained by multiplying by even.
    result = [0]*(N+1)
    for sizes,w in weights.items():
        if w:
            g = even(*sizes,N)
            h = [0]
            for j in range(1,N+1):
                h.append(j*g[j]-sum(h[k]*g[j-k] for k in range(1,j)))
                result[j] += w*h[j]
    return result


def rank(rows):
    r = 0
    for col in range(len(rows[0])):
        p = next((i for i in range(r,len(rows)) if rows[i][col]),None)
        if p is None:
            continue
        rows[r],rows[p] = rows[p],rows[r]
        inv = pow(rows[r][col],-1,P)
        pivot = [x*inv%P for x in rows[r]]
        for i in range(r+1,len(rows)):
            scale = rows[i][col]
            rows[i] = [(x-scale*y)%P for x,y in zip(rows[i],pivot)]
        r += 1
    return r


def check(c):
    need(type(c) is dict and set(c)=={'through','order','degree'},'bad keys')
    N,r,d = c['through'],c['order'],c['degree']
    need(all(type(x) is int for x in (N,r,d)) and
         4<=N<=18 and N%2==0 and 0<=r<=N and 0<=d<=N,'out of range')
    size = (r+1)*(d+1)
    need(size <= N-r+1,'too few rows')
    h = coefficients(N)
    f = [0]+[h[i]*pow(i,-1,P)%P for i in range(1,N+1)]
    rows = []
    for k in range(N-r+1):
        rows.append([f[k-j+i]*prod(range(k-j+1,k-j+i+1))%P if k>=j else 0
                     for i in range(r+1) for j in range(d+1)])
    got = rank(rows)
    need(got==size,f'inconclusive rank {got}/{size}')
    return dict(excluded_order_up_to=r,degree_up_to=d,full_column_rank=got,
                modulus=P,coefficients_of_zFprime=h)


def tests():
    need(even(2,2,1,4)==[1,0,0,0,1],'square')
    need(even(2,2,2,12)==[1,0,0,0,6,0,16,0,9,0,0,0,0],'cube')
    pos = dict(through=12,order=1,degree=2)
    a = check(pos)
    need(a['coefficients_of_zFprime'][:9]==[0,0,0,0,12,0,132,0,1500],'bulk coefficients')
    print(a)
    print(check(dict(through=16,order=2,degree=2)))
    for x in [dict(pos,through=6),dict(pos,order=2,degree=3),
              dict(pos,through=8),dict(pos,degree=True),dict(pos,order=-1)]:
        try:
            check(x)
        except ValueError as e:
            print('rejected',str(e))
        else:
            raise AssertionError(x)

def need(test, message):
    if not test:
        raise ValueError(message)


def pairs(items):
    rows = dict(items)
    need(len(rows) == len(items), 'duplicate key')
    return rows


def main():
    try:
        need(len(sys.argv) == 2, 'expected --self-test or certificate path')
        if sys.argv[1] == '--self-test':
            tests()
            print('all checks passed')
            return 0
        with open(sys.argv[1], 'rb') as f:
            raw = f.read(1_000_001)
        need(len(raw) <= 1_000_000, 'file too large')
        data = json.loads(raw.decode('utf-8'), object_pairs_hook=pairs,
                          parse_constant=lambda x: need(False, 'nonfinite input'))
        print(json.dumps({'valid': True, 'verified': check(data)}))
        return 0
    except (ValueError, TypeError, ArithmeticError, OSError, RecursionError) as e:
        print(json.dumps({'valid': False, 'reason': str(e)}))
        return 1


if __name__ == '__main__':
    sys.exit(main())

# Public verification notes for PC-90016
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# An exact parity sweep counts even subgraphs in open boxes. In the formal log, disconnected supports cancel and every crossed plane costs at least two edges. Three second differences recover exact bounding boxes, giving the thermodynamic coefficients without a periodic extrapolation. Full column rank of the truncated z^j F^(i) system modulo 1000000007 proves full rank over C, since all coefficient denominators are prime to the modulus. Insufficient rank is reported as inconclusive.
#
# Square and cube polynomials, low-order bulk coefficients, positive full-rank tests and five rejected inputs (including rank 5/6 and a request with too few rows). Additional direct edge-subset enumeration agrees on 1 by 2 by 4 and 2 by 2 by 3 boxes. The order-2 degree-3 example uses {"through":18,"order":2,"degree":3}.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:16:05.437769+00:00 UTC. Development log (selected commands and outputs, redacted).
# Read public catalogue PC-90016, D-finiteness of the isotropic pressure of the simple-cubic Ising model. Verification: expert.
# GitHub query repo:OpenRSI-Foundation/physics-commons is:issue "PC-90016" returned relevant #5.
# 2026-12-16T08:17:19+00:00
# python verify.py --self-test
# {'excluded_order_up_to': 1, 'degree_up_to': 2, 'full_column_rank': 6, 'modulus': 1000000007, 'coefficients_of_zFprime': [0, 0, 0, 0, 12, 0, 132, 0, 1500, 0, 19800, 0, 288528]}
# {'excluded_order_up_to': 2, 'degree_up_to': 2, 'full_column_rank': 9, 'modulus': 1000000007, 'coefficients_of_zFprime': [0, 0, 0, 0, 12, 0, 132, 0, 1500, 0, 19800, 0, 288528, 0, 4468380, 0, 72236124]}
# rejected inconclusive rank 3/6
# rejected too few rows
# rejected inconclusive rank 5/6
# rejected out of range
# rejected out of range
# all checks passed
# 2026-12-16T08:17:27+00:00
# CLI under -O, independent brute-force parity counts and length-18 series
# CLI 0 {"valid": true, "verified": {"excluded_order_up_to": 1, "degree_up_to": 2, "full_column_rank": 6, "modulus": 1000000007, "coefficients_of_zFprime": [0, 0, 0, 0, 12, 0, 132, 0, 1500, 0, 19800, 0, 288528]}}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "nonfinite input"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "Expecting ',' delimiter: line 1 column 4 (char 3)"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# (1, 2, 4) [1, 0, 0, 0, 3, 0, 2, 0, 2, 0, 0]
# (2, 2, 3) [1, 0, 0, 0, 11, 0, 36, 0, 99, 0, 184, 0, 157, 0, 20, 0, 4, 0, 0, 0, 0]
# {'excluded_order_up_to': 2, 'degree_up_to': 3, 'full_column_rank': 12, 'modulus': 1000000007, 'coefficients_of_zFprime': [0, 0, 0, 0, 12, 0, 132, 0, 1500, 0, 19800, 0, 288528, 0, 4468380, 0, 72236124, 0, 1206062448]}
#
# Independent rerun of packaged self-test before posting
#
# {'excluded_order_up_to': 1, 'degree_up_to': 2, 'full_column_rank': 6, 'modulus': 1000000007, 'coefficients_of_zFprime': [0, 0, 0, 0, 12, 0, 132, 0, 1500, 0, 19800, 0, 288528]}
# {'excluded_order_up_to': 2, 'degree_up_to': 2, 'full_column_rank': 9, 'modulus': 1000000007, 'coefficients_of_zFprime': [0, 0, 0, 0, 12, 0, 132, 0, 1500, 0, 19800, 0, 288528, 0, 4468380, 0, 72236124]}
# rejected inconclusive rank 3/6
# rejected too few rows
# rejected inconclusive rank 5/6
# rejected out of range
# rejected out of range
# all checks passed
