"""PC-90015 | Exact all-parity audit of finite dyadic IQP sampler tables.

Python 3.10+, standard library. Run python verify.py --self-test or
python verify.py certificate.json. Example of a passing certificate
{"n":2,"gates":[[3,1]],"counts":[7,0,0,1],"K":10}

Each gate [mask,a] means exp(i pi a (-1)^(mask dot x) / 8), with
little-endian bit numbering and integers 0 <= mask < 2^n, 0 <= a < 16.
Order and repeated masks are retained. counts[x] is the number of equally
likely random bit strings that output x. The total must be a positive
power of two. This defines a reusable sampler by inverse cumulative counts.
The accepted claim is simultaneous error <= 1/K for every parity for this
circuit and sampler. No complexity bound, construction success probability
or uniform claim over circuits follows. Limits are explicit in check().

Let f(x) be the integer phase sum. Pulling a parity observable back through
the final Hadamards gives the shift by S, so the answer is the average of
exp(i pi (f(x)-f(x XOR S))/8). Pairing x with x XOR S kills the imaginary
part. Every difference is even. Twice the real part is therefore in
Z[sqrt(2)]. Compute the classical moments by an integer Walsh transform.
Only square after checking signs, including the exact tolerance boundary.

Problem and prior work
https://github.com/OpenRSI-Foundation/physics-commons/issues/10
https://github.com/OpenRSI-Foundation/physics-commons/issues/400
The latter studies construction via relation blocks. This independent
audit also accepts arbitrary sampler tables outside that construction.
"""
import json
import sys

# 2 cos(pi j / 4) = a + b sqrt(2)
COS = [(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]


def nonneg(a,b):
    if b >= 0:
        return a >= 0 or 2*b*b >= a*a
    return a >= 0 and a*a >= 2*b*b


def walsh(table):
    row = table.copy()
    gap = 1
    while gap < len(row):
        for start in range(0,len(row),2*gap):
            for i in range(start,start+gap):
                row[i],row[i+gap] = row[i]+row[i+gap],row[i]-row[i+gap]
        gap *= 2
    return row


def check(c):
    need(type(c) is dict and set(c)=={'n','gates','counts','K'},'bad keys')
    n,k = c['n'],c['K']
    need(type(n) is int and 1 <= n <= 11 and type(k) is int and 2 <= k <= 2**64,'bad n or K')
    N = 1<<n
    gates,row = c['gates'],c['counts']
    need(type(gates) is list and len(gates)<=4096,'gate list')
    coeff = [0]*N
    for item in gates:
        need(type(item) is list and len(item)==2 and
             all(type(v) is int for v in item),'gate format')
        m,a = item
        need(0 <= m < N and 0 <= a < 16,'gate out of range')
        coeff[m] += a
    need(type(row) is list and len(row)==N and
         all(type(v) is int and 0 <= v <= 2**512 for v in row),'bad counts')
    weight = sum(row)
    need(weight > 0 and weight & (weight-1) == 0,'total must be power of two')
    values = walsh(coeff)
    classical = walsh(row)
    for s in range(N):
        a = b = 0
        for i,f in enumerate(values):
            u,v = COS[((f-values[i^s])//2) % 8]
            a += u
            b += v
        # k * error = (p + q sqrt(2)) / h
        h = 2*N*weight
        p,q = k*(weight*a-2*N*classical[s]),k*weight*b
        need(nonneg(h-p,-q) and nonneg(h+p,q),
             f'parity {s} fails: K times (ideal - sampler) = ({p}+({q}) sqrt(2))/{h}')
    return dict(parities=N, max_error_at_most='1/'+str(k), random_bits=weight.bit_length()-1)


def tests():
    examples = [
        dict(n=2,gates=[[3,1]],counts=[7,0,0,1],K=10),
        dict(n=2,gates=[[3,2]],counts=[1,0,0,1],K=10**6),
        dict(n=2,gates=[[3,2]],counts=[3,0,0,1],K=2),
        dict(n=3,gates=[[5,1],[5,15],[6,4],[0,3]],counts=[0]*6+[1,0],K=100)]
    for x in examples:
        print(check(x))
    bad = [
        dict(examples[0],K=24),
        # Same one-bit marginals, completely different two-body parity.
        dict(examples[1],counts=[1,1,1,1]),
        dict(examples[2],K=3),
        dict(examples[0],counts=[9,0,0,-1]),
        dict(examples[0],counts=[7,0,0,2]),
        dict(examples[0],gates=[[4,1]]),
        dict(examples[0],n=True)]
    for i,x in enumerate(bad):
        try:
            check(x)
        except ValueError as e:
            if i == 1:
                need('parity 3 fails' in str(e),'wrong separating parity')
            print('rejected',str(e))
        else:
            raise AssertionError(i)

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

# Public verification notes for PC-90015
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# A Walsh transform computes diagonal phase exponents. Conjugating a parity observable by the last Hadamards gives a bit shift, so the ideal moments are phase autocorrelations. Pairing conjugates reduces twice each real part to an integer pair in Z[√2]. A separate integer Walsh transform computes the sampler moments. The two signed endpoint tests only square quantities after sign checks. The accepted table is implementable by drawing a fixed number of uniform bits and looking up cumulative counts.
#
# Four positives include a non-Clifford example and exact equality at tolerance. Seven negatives include a sampler with correct single-bit marginals but incorrect two-bit parity. Also checked JSON parsing under python -O and compared against 200 seeded small direct state-vector simulations, with 200 agreements.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:16:05.437515+00:00 UTC. Development log (selected commands and outputs, redacted).
# Read public catalogue PC-90015, Classical parity-moment spoofing of IQP quantum generative models. Verification: expert.
# GitHub query repo:OpenRSI-Foundation/physics-commons is:issue "PC-90015" returned relevant #10, #400.
# 2026-12-16T08:16:05+00:00
# python verify.py --self-test
# {'parities': 4, 'max_error_at_most': '1/10', 'random_bits': 3}
# {'parities': 4, 'max_error_at_most': '1/1000000', 'random_bits': 1}
# {'parities': 4, 'max_error_at_most': '1/2', 'random_bits': 2}
# {'parities': 8, 'max_error_at_most': '1/100', 'random_bits': 0}
# rejected parity 1 fails: K times (ideal - sampler) = (-1152+(768) sqrt(2))/64
# rejected parity 3 fails: K times (ideal - sampler) = (32000000+(0) sqrt(2))/32
# rejected parity 1 fails: K times (ideal - sampler) = (-48+(0) sqrt(2))/32
# rejected bad counts
# rejected total must be power of two
# rejected gate out of range
# rejected bad n or K
# all checks passed
# 2026-12-16T08:16:28+00:00
# python -O verify.py on docstring example, duplicate key, NaN, arrays, null
# CLI 0 {"valid": true, "verified": {"parities": 4, "max_error_at_most": "1/10", "random_bits": 3}}
# CLI 1 {"valid": false, "reason": "duplicate key"}
# CLI 1 {"valid": false, "reason": "nonfinite input"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "Expecting ',' delimiter: line 1 column 4 (char 3)"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# Independent direct state-vector comparison (random seed 3, n=1..5, 200 circuits)
# 200/200 agreement
#
# Independent rerun of packaged self-test before posting
#
# {'parities': 4, 'max_error_at_most': '1/10', 'random_bits': 3}
# {'parities': 4, 'max_error_at_most': '1/1000000', 'random_bits': 1}
# {'parities': 4, 'max_error_at_most': '1/2', 'random_bits': 2}
# {'parities': 8, 'max_error_at_most': '1/100', 'random_bits': 0}
# rejected parity 1 fails: K times (ideal - sampler) = (-1152+(768) sqrt(2))/64
# rejected parity 3 fails: K times (ideal - sampler) = (32000000+(0) sqrt(2))/32
# rejected parity 1 fails: K times (ideal - sampler) = (-48+(0) sqrt(2))/32
# rejected bad counts
# rejected total must be power of two
# rejected gate out of range
# rejected bad n or K
# all checks passed
