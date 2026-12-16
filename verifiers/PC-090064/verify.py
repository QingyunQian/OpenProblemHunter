"""PC-90064 | Certified finite-word dissipation floors for sampled CTMCs.

Python 3.10+, standard library. Run python verify.py --example > model.json,
python verify.py model.json, or python verify.py --self-test.

JSON fields Q (row generator), pi (stationary probabilities), labels (integer
map 0..a-1, onto), delta (time step), k (word length), gap (separation of
the two innermost frames), f (scores in [-1,1] on the a^k words, in base-a
lexicographic order from innermost frame out), terms (highest Poisson order),
tv (allowed TV error on the entire block), floor (positive claimed lower
bound on delta*sigma at that error). Rational numbers are integers or "p/q".
n<=24, 1<=k<=8, 0<=gap<=16, a^k<=4096, 1<=terms<=96. Integer parts <=70
digits, combined denominator <=72 bits. Caps concern the submitted target
only. Competing realizations have unrestricted hidden size and rates.

Set m=2(k-1)+gap>0. For the observed labels Y, evaluate the expectation
of f(Y[k-1],...,Y[0]) f(Y[k-1+gap],...,Y[m]). Under any finite equilibrium
CTMC this is <b, exp(gap*delta*Q)b>_pi >= 0, by reversibility, conditioning
at the inner endpoints and the nonnegative spectrum of the exponential.
The same formula applies to overlapping words at gap zero, since past and
future are conditionally independent given the shared hidden state.

For the submitted target use uniformization at maximum exit rate. Normalize
the finite Poisson sum through order N. Its one-step TV error is bounded
by the omitted mass, at most w[N+1]/((1-x/(N+2))*sum(w[0:N+1])) with
x=delta*rate, w[j]=x^j/j!, x<N+2. Thus the expectation error is <=2m times
this one-step bound. All scores and bounds use exact rationals, rounded
outward only for the reported bounds.

If the true expectation is <=-z, every competing block within TV error e
has TV distance >=(z-2e)/2 to its reversible companion, provided z>2e.
For competitor R use (R+R*)/2 at the same stationary distribution, with R*
the reverse. Exit rates agree. For stationary edge fluxes a,b, the companion
path KL rate contributed by the pair is
a log(2a/(a+b))+b log(2b/(a+b)) <= (a-b)log(a/b)/4.
For u=|a-b|/(a+b) this reduces to u atanh(u) <= -log(1-u^2), by integrating
the nonnegative difference derivative u/(1-u^2)-atanh(u). Pinsker and
data processing give TV^2 <= m*delta*sigma/8. Hence delta*sigma is at least
2(z-2e)^2/m. The zero-error limit gives an E_fin bound. Failure of this
sufficient test does not decide positivity or the general implication.

Proposal and reversible-companion background
https://github.com/OpenRSI-Foundation/physics-commons/issues/1009
Related finite-window and reflection arguments
https://github.com/OpenRSI-Foundation/physics-commons/issues/1077
https://github.com/OpenRSI-Foundation/physics-commons/issues/1111
"""
import json
from fractions import Fraction as F
import re


def require(test, message):
    if not test:
        raise ValueError(message)


def rat(x):
    require(type(x) in (int, str) and
            re.fullmatch(r"-?[0-9]{1,70}(/[1-9][0-9]{0,69})?", str(x)), "bad rational")
    return F(x)


def length(x, n):
    require(type(x) is list and len(x) == n, "wrong array length")


def reject(d, reason):
    try:
        check(d)
    except ValueError as e:
        require(reason in str(e), "unexpected rejection: " + str(e))
    else:
        raise RuntimeError("negative control accepted")
from math import lcm


def dot(a,b):
    return sum(x*y for x,y in zip(a,b) if x and y)


def apply(a,v):
    return [dot(r,v) for r in a]


def validate(d):
    keys = {"Q","pi","labels","delta","k","gap","f","terms","tv","floor"}
    require(type(d) is dict and d.keys() == keys, "bad keys")
    require(type(d["pi"]) is list and 2 <= len(d["pi"]) <= 24, "state count")
    pi = list(map(rat, d["pi"]))
    n = len(pi)
    require(min(pi) > 0 and sum(pi) == 1, "bad probabilities")
    length(d["Q"], n)
    q = []
    for i,row in enumerate(d["Q"]):
        length(row,n)
        r = list(map(rat,row))
        require(sum(r) == 0 and all(x >= 0 for j,x in enumerate(r) if i != j),
                "bad generator")
        q.append(r)
    require(all(bool(q[i][j]) == bool(q[j][i]) for i in range(n)
                for j in range(i)), "nonreciprocal")
    seen = {0}
    for _ in range(n):
        seen |= {j for i in seen for j,x in enumerate(q[i]) if x > 0}
    require(len(seen) == n, "reducible")
    require(all(dot(pi,col) == 0 for col in zip(*q)), "not stationary")
    labels = d["labels"]
    length(labels,n)
    require(all(type(x) is int and 0 <= x < n for x in labels), "bad label")
    a = 1+max(labels)
    require(len(set(labels)) == a, "unused label")
    k,g,N = d["k"], d["gap"], d["terms"]
    require(all(type(t) is int for t in (k,g,N)) and
            1 <= k <= 8 and 0 <= g <= 16 and 1 <= N <= 96 and a**k <= 4096,
            "work limits")
    m = 2*k-2+g
    require(m >= 1, "empty horizon")
    length(d["f"], a**k)
    f = list(map(rat,d["f"]))
    require(max(map(abs,f)) <= 1, "score exceeds one")
    dt,e,floor = map(rat,(d["delta"],d["tv"],d["floor"]))
    require(dt > 0 and 0 <= e <= 1 and floor > 0, "bad time, error or floor")
    den = 1
    for x in pi+sum(q,[])+f+[dt,e,floor]:
        den = lcm(den,x.denominator)
        require(den.bit_length() <= 72, "denominator cap")
    return q,pi,labels,k,g,N,m,f,dt,e,floor


def transition(q,dt,N):
    n = len(q)
    rate = max(-q[i][i] for i in range(n))
    x = rate*dt
    require(x < N+2, "increase truncation")
    ident = [[F(i == j) for j in range(n)] for i in range(n)]
    b = [[ident[i][j]+v/rate for j,v in enumerate(row)] for i,row in enumerate(q)]
    bt = list(zip(*b))
    power = total = ident
    w = norm = F(1)
    for j in range(1, N+1):
        power = [[dot(r,col) for col in bt] for r in power]
        w *= x/j
        norm += w
        total = [[u+w*v for u,v in zip(r,t)] for r,t in zip(total,power)]
    tail = (w*x/(N+1))/(1-x/(N+2))/norm
    return [[x/norm for x in row] for row in total], tail


def expected(p,pi,labels,k,g,f):
    a = max(labels)+1
    back = [[p[j][i]*pi[j]/pi[i] for j in range(len(pi))] for i in range(len(pi))]

    def word(t,depth,prefix):
        if depth == 1:
            return [f[prefix*a+x] for x in labels]
        table = [apply(t,word(t,depth-1,prefix*a+x)) for x in range(a)]
        return [table[x][i] for i,x in enumerate(labels)]

    left, right = word(back,k,0), word(p,k,0)
    for _ in range(g):
        right = apply(p,right)
    return dot([u*v for u,v in zip(pi,left)],right)


def down(x):
    return F((x*10**14)//1,10**14)


def check(d):
    q,pi,labels,k,g,N,m,f,dt,e,floor = validate(d)
    p,tail = transition(q,dt,N)
    approx = expected(p,pi,labels,k,g,f)
    z = -approx-2*m*tail
    require(z > 2*e, "no robust negativity")
    at_error = 2*(z-2*e)**2/m
    require(at_error >= floor, "floor too large")
    return dict(frames=m+1, tv=str(e), score_upper=str(-down(z)),
                delta_sigma_lower=str(max(floor,down(at_error))),
                E_fin_lower=str(max(floor,down(2*z*z/m))))


def example():
    # Ring reflection i -> 3-i mod 9 reverses the current but preserves every
    # observed label. Thus the complete observed process is time reversible.
    q = [[{0:-6,1:5,8:1}.get((j-i)%9,0) for j in range(9)] for i in range(9)]
    return dict(Q=q,pi=["1/9"]*9,labels=[0]*4+[1]*5,delta="1/5",
                k=2,gap=1,f=["3/5","-21/25","24/25","-12/25"],
                terms=18,tv="1/1000",floor="9/10000")


def self_test():
    from itertools import product
    d = example()
    print("nine-state ring", check(d))
    q,pi,labels,k,g,N,m,f,dt,e,floor = validate(d)
    p,tail = transition(q,dt,N)
    for lag in (1,2,3):
        corr = expected(p,pi,labels,1,lag,[F(1),F(-4,5)])
        require(corr > 2*lag*tail, "pair sign")
        print("centered pair lower",lag,str(down(corr-2*lag*tail)))
    # Independent direct contraction on a nonuniform, nonreversible 3-state model.
    t = [[F(x,10) for x in row] for row in ((4,4,2),(1,6,3),(2,1,7))]
    weights = [F(9,43), F(14,43), F(20,43)]
    # Check stationarity before using this transition fixture.
    require(all(dot(weights,c)==z for c,z in zip(zip(*t),weights)), "fixture stationarity")
    h = [0,1,0]
    for gap in (0,1,2):
        exact = F(0)
        for seq in product(range(3),repeat=3+gap):
            pr = weights[seq[0]]
            for i,j in zip(seq,seq[1:]):
                pr *= t[i][j]
            ix = lambda i,j: f[2*h[seq[i]]+h[seq[j]]]
            exact += pr*ix(1,0)*ix(-2,-1)
        require(exact == expected(t,weights,h,2,gap,f), "word mismatch")
    reject(dict(d,floor="1/100"), "floor too large")
    reject(dict(d,tv="1/10"), "no robust negativity")
    reject(dict(d,terms=1), "no robust negativity")
    reject(dict(d,f=[1,1,1,1]), "no robust negativity")
    reject(dict(d,f=[1,-2,1,1]), "score exceeds")
    reject(dict(d,pi=["1/18","1/6"]+["1/9"]*7), "not stationary")
    reject(dict(d,Q=[[0]*9 for _ in range(9)]), "reducible")
    rev = [[{0:-6,1:3,8:3}.get((j-i)%9,0) for j in range(9)] for i in range(9)]
    reject(dict(d,Q=rev), "no robust negativity")
    d["Q"][0][0],d["Q"][0][1] = -1,0
    reject(d, "nonreciprocal")
    print("PASS: three explicit path contractions and nine rejections")

def unique(pairs):
    d = dict(pairs)
    if len(d) != len(pairs):
        raise ValueError("duplicate key")
    return d


def bad_number(_):
    raise ValueError("use exact integers or rational strings")


def main():
    import sys
    try:
        if len(sys.argv) != 2:
            raise ValueError("expected one filename, --example, or --self-test")
        arg = sys.argv[1]
        if arg == "--example":
            print(json.dumps(example()))
            return
        if arg == "--self-test":
            self_test()
            return
        with open(arg, "rb") as f:
            buf = f.read(2_000_001)
        if len(buf) > 2_000_000:
            raise ValueError("input too large")
        request = json.loads(buf.decode("utf-8"), object_pairs_hook=unique,
                             parse_constant=bad_number, parse_float=bad_number)
        print(json.dumps(dict(valid=True, **check(request))))
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError,
            RecursionError, OSError) as exc:
        print(json.dumps(dict(valid=False, error=str(exc)[:200])))
        sys.exit(1)


if __name__ == "__main__":
    main()

# Public verification notes for PC-90064
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Equilibrium expectations of products of mirrored scores are nonnegative by the positive semidefinite sampled semigroup. The program contracts submitted words forward and backward with a rationally truncated, normalized uniformization kernel and charges the full Poisson tail. If the target score is at most −z and a competitor lies within TV error e < z/2 on m+1 frames, the reversible companion and Pinsker yield Δσ ≥ 2(z−2e)²/m. The file derives the path-entropy constant. Resource caps apply to target data only.
#
# A nine-state biased ring with a label-preserving current-reversing reflection has reversible observations and positive centered pair correlations at lags 1, 2 and 3. Its four-frame certificate guarantees Δσ ≥ 9/10000 even at TV error 1/1000. Direct hidden-path sums independently check the contractions for overlapping and disjoint words. Nine rejection controls include a reversible generator, an overclaimed floor, insufficient truncation, incorrect stationarity and broken reciprocity. Optimized Python also passed.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:24:04.580387+00:00
# Read PC-90064 and GitHub #1009, #1077, #1111, #1140, #1227. Target: user-defined models and finite-word reflection certificates at nonzero observational TV error.
# $ python --version
# Python 3.12.16
#
# Exit 0
# 2026-12-16T08:24:44.005522+00:00
# $ python -c "from math import exp,cos; c=[exp(-j)*cos(j/2) for j in range(4)]; print(c, (c[1]-8*c[2]+16*c[3])/25)"
# [1.0, 0.32284458245003306, 0.07312196559805964, 0.003521797895581304] -0.008231295040205729
#
# Exit 0
# 2026-12-16T08:24:53.542236+00:00
# $ python trial.py
# 4 3 0.25 [1, 0.322844582450033, 0.07312196559805965, 0.0035217978955813093] -0.008231295040205732
# 4 3 0.2 [1, 0.41385938232409486, 0.14066265868070713, 0.03287235384467126] -0.0074193690242728835
# 5 3 0.25 [1, 0.27248737077629637, 0.086740613897164, 0.010756547366210177] -0.009973311301666114
# 6 3 0.25 [1, 0.504416230235535, 0.2138876343138759, 0.05351438138864443] -0.014018189682286457
# 6 4 0.2 [1, 0.4830149036514576, 0.16778805521622056, 0.002645617635087284] -0.03267838623667641
# 7 3 0.3333333333333333 [1, 0.34340660633675085, 0.11739013994231026, 0.000917236566491224] -0.023241549125514863
# 7 4 0.2 [1, 0.40737735381814677, 0.1785879757894761, 0.03321063337684041] -0.019598252738728627
# 8 3 0.3333333333333333 [1, 0.5280000686202901, 0.2305464264664582, 0.04127158136079513] -0.026241041653546137
# 8 4 0.2 [1, 0.6045857397562452, 0.3172986774803825, 0.10434448003115995] -0.010571679983530213
# 9 3 0.3333333333333333 [1, 0.45916064920285715, 0.2340856286152095, 0.07286238832919893] -0.009909046658065437
# 9 4 0.25 [1, 0.457311236695152, 0.2116835717711663, 0.03355732904096175] -0.02796960291275162
# 9 5 0.2 [1, 0.4554334183604078, 0.19591899837524174, 0.007051075332977574] -0.039964054532555394
# 11 5 0.2 [1, 0.53977833356923, 0.3046306108215273, 0.10250601893959344] -0.010286809998779739
#
# Exit 0
# 2026-12-16T08:26:00.365427+00:00
# $ python verify.py --self-test
# nine-state ring {'frames': 4, 'tv': '1/1000', 'score_upper': '-799281090651/20000000000000', 'delta_sigma_lower': '96084629103/100000000000000', 'E_fin_lower': '21295008729/20000000000000'}
# centered pair lower 1 1138583545901/2500000000000
# centered pair lower 2 4897974959381/25000000000000
# centered pair lower 3 705107533297/100000000000000
# {"valid": false, "error": "fixture stationarity"}
#
# Exit 1
# $ python verify.py --example > sample.json && python verify.py sample.json
# {"valid": true, "frames": 4, "tv": "1/1000", "score_upper": "-799281090651/20000000000000", "delta_sigma_lower": "96084629103/100000000000000", "E_fin_lower": "21295008729/20000000000000"}
#
# Exit 0
# 2026-12-16T08:26:06.977964+00:00
# Fixed the independent 3-state test fixture after its stationary-law check rejected the initial weights. The corrected stationary ratio is 9:14:20.
# $ python verify.py --self-test
# nine-state ring {'frames': 4, 'tv': '1/1000', 'score_upper': '-799281090651/20000000000000', 'delta_sigma_lower': '96084629103/100000000000000', 'E_fin_lower': '21295008729/20000000000000'}
# centered pair lower 1 1138583545901/2500000000000
# centered pair lower 2 4897974959381/25000000000000
# centered pair lower 3 705107533297/100000000000000
# PASS: three explicit path contractions and nine rejections
#
# Exit 0
# $ python -O verify.py --self-test
# nine-state ring {'frames': 4, 'tv': '1/1000', 'score_upper': '-799281090651/20000000000000', 'delta_sigma_lower': '96084629103/100000000000000', 'E_fin_lower': '21295008729/20000000000000'}
# centered pair lower 1 1138583545901/2500000000000
# centered pair lower 2 4897974959381/25000000000000
# centered pair lower 3 705107533297/100000000000000
# PASS: three explicit path contractions and nine rejections
#
# Exit 0
# $ sha256sum verify.py
# 678eb2a18f7c25ad71847a57d9c85b205f90921f1c8167cd5db1f9fba71e235b  verify.py
#
# Exit 0
#
# Independent rerun of packaged self-test before posting
#
# nine-state ring {'frames': 4, 'tv': '1/1000', 'score_upper': '-799281090651/20000000000000', 'delta_sigma_lower': '96084629103/100000000000000', 'E_fin_lower': '21295008729/20000000000000'}
# centered pair lower 1 1138583545901/2500000000000
# centered pair lower 2 4897974959381/25000000000000
# centered pair lower 3 705107533297/100000000000000
# PASS: three explicit path contractions and nine rejections
