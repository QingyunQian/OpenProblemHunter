# SPDX-License-Identifier: Apache-2.0
"""PC-2939 | Certified lifetime crossings under a local thermal semigroup.

Use python3 -I verify.py --self-test, --example, or certificate.json.
UTF-8 JSON <=1MB. All numbers in the input are integers. Exact keys:
sites gives 2..23 distinct XYZ triples in 0..99 (one qubit per site).
range is a bound 1..8 on the Chebyshev diameter of any check. X and Z
are lists of at most 256 distinct positive CSS check supports per type,
each a sorted list of 1..16 zero-based qubit indices. Encode exactly one
qubit. One unit of energy per violated check, including redundant ones.
symmetries gives <=24 site permutations as lists of images. Only exact
Hamiltonian symmetries pass. They need not be spatial isometries.
base is an integer q in 2..100, inverse temperature ln(q). start, end,
target are positive rationals as [numerator,denominator], entries <=2^50,
start<end, 1/2<target<1. At most 8192 states per sector, 64 after lumping.
A positive result certifies that the optimal entanglement fidelity drops
through target strictly between start and end. Finite blocks and this
specific bath only. No exponent, robustness or thermodynamic claim.

Dynamics. For each site and type X or Z independently use a unit
proposal rate for applying that Pauli. Accept with probability
q^(-max(0,energy_after-energy_before)). A quantum realization has
Lindblad jumps sqrt(rate) times the Pauli times the projector on each
syndrome pattern of the incident anticommuting checks. All are local.
Their forward and reverse rates obey Gibbs detailed balance. There is
no intervention during storage. Starting from encoded input, the
state stays a mixture of Pauli translates of the logical state. Indeed
each translate has definite syndrome, so the gain and loss terms act
as the corresponding classical jumps and holding terms. A Hamiltonian
commutator with the unperturbed Hamiltonian vanishes on this mixture.
X and Z sectors are independent because their energies are separable.

Optimal readout. Track each pure sector modulo its stabilizer group by
binary elimination. For each syndrome there are exactly two states
differing by the nontrivial pure logical L, verified by enumeration.
With both sectors combined there are four logical Paulis. Measuring
syndrome first is lossless since the mixture is block diagonal. After
bringing that syndrome space back to the code, the best entanglement
fidelity contribution is the largest unnormalized Pauli probability:
for ANY recovery with qubit Kraus operators K_j the coefficients
f(P)=sum_j |tr(K_j P)|^2 / 4 are nonnegative and sum to one by Pauli
orthogonality and trace preservation. Inverting the most likely Pauli
attains this maximum. Summing the maxima factorizes over X and Z.
The corresponding optimal half-diamond error is one minus this fidelity
by the Bell-projector test and the Pauli correction upper bound.
Fidelity cannot improve with time since extra passive evolution could
be appended as part of an earlier recovery. Continuity follows from
the matrix exponential and finite maximization.

Compression. The supplied permutations preserve each set of checks.
They act on quotient states and commute with the rate matrix. From the
zero initial state, probabilities are constant per orbit. The logical
difference L is unique and invariant, hence pairs orbit i with j of
the same size (possibly itself). For orbit masses p, sector success
is sum_i max(p_i,p_j)/2. Push all site moves of a representative to
orbits to build the exact proposal matrix P. Check reversibility against
orbit size times Gibbs weight, retaining rejected moves on the diagonal.

Certified times. The generator is n(P-I) in each sector. Choose s so
a=n*t/2^s <=1. Sum through degree 37 of the nonnegative Poisson mixture
exp(-a) sum_k (a^k/k!) P^k with an odd Taylor lower bound on exp(-a).
Entries are nonnegative and rounded down using integers in units of
2^-152. Repeated squaring s times with the same downward rounding leaves
a componentwise lower bound. The missing row mass bounds ALL omitted
mass exactly from above, including truncation and rounding. The sector
success expression is monotone and 1-Lipschitz in L1, so adding that
missing mass bounds it from above. Multiply the two intervals and check
the strict crossing before outward rounding to units of 10^-18.

The 15-site example uses all nonzero linear X checks on punctured F_2^4
and all zero-XOR four-site Z checks, in a 2 by 2 by 4 embedding.
These redundant terms affect the physical rates. Its long finite
lifetime alone gives no evidence for scaling under uniform locality.
Problem context: https://arxiv.org/abs/2605.10943
"""
import sys, json
from copy import deepcopy

def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def integer(a, low, high):
    need(type(a) is int and low <= a <= high, "integer out of range")
    return a


def items(a, low, high):
    need(type(a) is list and low <= len(a) <= high, "list length")
    return a


def fields(d, keys):
    need(type(d) is dict and set(d) == set(keys.split()), "fields")


def rejects(examples):
    for i, d in enumerate(examples):
        try:
            verify(d)
        except ValueError as exc:
            print("reject", i+1, str(exc))
        else:
            raise RuntimeError("false acceptance " + str(i+1))
    print("rejections", len(examples))

from collections import Counter
from fractions import Fraction as Q

def rank(rows):
    b = {}
    for x in rows:
        while x:
            j = x.bit_length()-1
            if j not in b:
                b[j]=x
                break
            x ^= b[j]
    return b


def permute(x,p):
    y = 0
    while x:
        i = x & -x
        y |= 1<<p[i.bit_length()-1]
        x ^= i
    return y


def validate(d):
    fields(d,"sites range X Z symmetries base start end target")
    xyz = [tuple(integer(a,0,99) for a in items(point,3,3))
           for point in items(d["sites"],2,23)]
    n = len(xyz)
    need(len(set(xyz))==n,"site collision")
    radius = integer(d["range"],1,8)
    G = []
    for kind in ["X","Z"]:
        rows = []
        for support in items(d[kind],0,256):
            q = [integer(i,0,n-1) for i in items(support,1,min(n,16))]
            need(q==sorted(set(q)),"support")
            for a in zip(*(xyz[i] for i in q)):
                need(max(a)-min(a)<=radius,"range")
            rows.append(sum(1<<i for i in q))
        need(len(rows)==len(set(rows)), "duplicate check")
        G.append(rows)
    need(all((x&z).bit_count()%2==0 for x in G[0] for z in G[1]),"noncommuting")
    need(sum(len(rank(g)) for g in G)==n-1, "requires k=1")
    perms = []
    for perm in items(d["symmetries"],0,24):
        p = [integer(i,0,n-1) for i in items(perm,n,n)]
        need(sorted(p)==list(range(n)), "permutation")
        for g in G:
            need(set(g)==set(permute(x,p) for x in g), "Hamiltonian symmetry")
        perms.append(p)
    def rational(a):
        return Q(*(integer(k,1,2**50) for k in items(a,2,2)))
    T,U,F = map(rational,[d["start"],d["end"],d["target"]])
    need(T<U and Q(1,2)<F<1,"interval or target")
    return n,G,perms,integer(d["base"],2,100),T,U,F


def model(n,stab,check,perms,base):
    pivot = sorted(rank(stab).items(),reverse=True)
    def reduce(x):
        for j,z in pivot:
            if x >> j & 1:
                x ^= z
        return x
    need(n-len(pivot)<=13,"quotient dimension")
    states = [0]
    for i in range(n):
        if reduce(1<<i)==1<<i:
            states.extend([x^(1<<i) for x in states])
    need(len(states)==1<<(n-len(pivot)), "quotient size")
    logical, = [v for v in states if v and all((h&v).bit_count()%2==0 for h in check)]
    orbit = {}
    reps = []
    for e in states:
        if e in orbit:
            continue
        q = [e]
        orbit[e] = len(reps)
        for x in q:
            for p in perms:
                w = reduce(permute(x,p))
                if w not in orbit:
                    orbit[w] = len(reps)
                    q.append(w)
        reps.append(e)
        need(len(reps)<=64,"compressed dimension")
    count = Counter(orbit.values())
    partner = [orbit[e^logical] for e in reps]
    need(all(orbit[e^logical]==partner[j] for e,j in orbit.items()),"partner action")
    need(all(partner[j]==i and count[i]==count[j] for i,j in enumerate(partner)),
         "involution")
    energy = [sum((e&h).bit_count()%2 for h in check) for e in reps]
    P = []
    flips = [reduce(1<<i) for i in range(n)]
    for i,e in enumerate(reps):
        row = [Q(0)]*len(reps)
        row[i] = Q(1)
        for f in flips:
            j = orbit[e^f]
            a = Q(1,n*base**max(0,energy[j]-energy[i]))
            row[i] -= a
            row[j] += a
        need(min(row)>=0 and sum(row)==1,"Markov row")
        P.append(row)
    g = [Q(count[i],base**energy[i]) for i in range(len(reps))]
    need(all(g[i]*row[j]==g[j]*P[j][i] for i,row in enumerate(P)
             for j in range(len(reps))), "detailed balance")
    return P,partner,len(states)


def mul(A,B,M):
    bt = list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col))//M for col in bt] for row in A]


def enclosure(data,n,t,bits=152,degree=37):
    P,mate,dim = data
    R = len(P)
    M = 1<<bits
    a = t*n
    s = 0
    while a>1:
        a /= 2
        s += 1
    v = z = Q(1)
    for i in range(1,degree+1):
        v *= -a/i
        z += v
    need(degree%2==1 and z>0,"exponential floor")
    w = int(z*M)
    H = [[int(x*M) for x in row] for row in P]
    A = [[M*int(i==j) for j in range(R)] for i in range(R)]
    B = [[0]*R for _ in range(R)]
    for k in range(degree+1):
        if k:
            w = (w*a.numerator)//(k*a.denominator)
            A = mul(A,H,M)
        for i,row in enumerate(A):
            for j,x in enumerate(row):
                B[i][j] += (w*x)//M
    for _ in range(s):
        B = mul(B,B,M)
    prob = B[0]
    lower = Q(sum(max(prob[i],prob[j]) for i,j in enumerate(mate)),2*M)
    upper = lower + Q(M-sum(prob),M)
    need(0 <= lower <= upper <= 1, "bounds")
    return lower,upper


def evaluate(d):
    n,G,perms,base,T,U,F = validate(d)
    pair = [model(n,G[i],G[1-i],perms,base) for i in range(2)]
    ranges = []
    for t in [T,U]:
        (a,b),(c,e) = [enclosure(data,n,t) for data in pair]
        ranges.append((a*c,b*e))
    return pair,ranges


def verify(d):
    pair,ranges = evaluate(d)
    target = Q(*d['target'])
    need(ranges[0][0] > target > ranges[1][1], "crossing not certified")
    scale = 10**18
    bounds = [[(x*scale).__floor__(),(y*scale).__ceil__()] for x,y in ranges]
    return dict(valid=True,start=d['start'],end=d['end'],target=d['target'],
                states=[z[2] for z in pair],orbits=[len(z[0]) for z in pair],
                fidelity_numerators=bounds,scale=scale)


def cube():
    faces = [[i for i in range(8) if i>>j&1==s] for j in range(3) for s in range(2)]
    return dict(sites=[[(i>>j)&1 for j in range(3)] for i in range(8)],
                X=faces,Z=faces[:4], base=8,range=1,
                symmetries=[[i^(1<<j) for i in range(8)] for j in range(3)],
                start=[3413,2048],end=[1707,1024],target=[9,10])


def example():
    from itertools import combinations
    X = [[x-1 for x in range(1,16) if (x&a).bit_count()%2] for a in range(1,16)]
    Z = [[i-1,j-1,k-1,l-1] for i,j,k,l in combinations(range(1,16),4)
         if i^j^k^l==0]
    perms = [[(i^((i>>a&1)<<b))-1 for i in range(1,16)]
             for a in range(4) for b in range(4) if a!=b]
    return dict(sites=[[i%2,i//2%2,i//4] for i in range(15)],X=X,Z=Z,
                base=16,range=3,symmetries=perms,start=[66174841,1],end=[66174842,1],target=[9,10])

def test():
    a = example()
    b = cube()
    small = dict(b,sites=[[0,0,0],[0,0,1]], X=[],Z=[[0]],symmetries=[],
                 start=[1,32],end=[1,8])
    for obj in [a, b, small, dict(a,base=2,start=[2037,512],end=[4075,1024])]:
        print(verify(obj))
    # Unencoded second spin under independent Poisson flips.
    for (l,u),time in zip(evaluate(small)[1],[Q(1,32),Q(1,8)]):
        v = z = Q(1)
        for i in range(1,61):
            v *= -2*time/i
            z += v
        need(l<=((1+z-v)/2)**2<=((1+z)/2)**2<=u, "free spin comparison")
    print("analytic free-spin comparison passed")
    # Independent orbit comparison at larger exponent precision
    n,G,perms,base,T,U,F = validate(b)
    for i in range(2):
        compressed = model(n,G[i],G[1-i],perms,base)
        full = model(n,G[i],G[1-i],[],base)
        L,R = enclosure(compressed,n,T)
        g,h = enclosure(full,n,T,200,51)
        need(L<=g<=h<=R,"unlumped control")
    print("unlumped comparison passed")
    bad_sym = [[1,0]+list(range(2,8))]
    rejects([dict(a,start=[66174842,1],end=[66174843,1]),
             dict(a,end=[264699365,4]),dict(a,base=2),dict(b,range=0),
             dict(a,range=2),dict(b,symmetries=bad_sym),dict(b,symmetries=[[0]*8]),
             dict(b,Z=b["Z"]*2),dict(b,X=[[0]]),dict(small,Z=[]),
             dict(a,symmetries=[]),dict(b,sites=[b["sites"][0]]*8),
             dict(b,start=[1,0]),dict(a,target=[True,1]),{}])

def unique(pairs):
    d = dict(pairs)
    need(len(d) == len(pairs), "repeated key")
    return d


def read(path):
    with open(path, "rb") as f:
        raw = f.read(1000001)
    need(len(raw) <= 1000000, "input exceeds one megabyte")
    return json.loads(raw.decode("utf8"), object_pairs_hook=unique)


if __name__ == "__main__":
    try:
        need(len(sys.argv) == 2, "pass --self-test, --example or JSON file")
        path = sys.argv[1]
        if path == "--self-test":
            test()
        elif path == "--example":
            print(json.dumps(example()))
        else:
            print(json.dumps(verify(read(path))))
    except (ValueError, OSError, TypeError, KeyError, RecursionError, OverflowError) as e:
        print(json.dumps(dict(valid=False, reason=str(e)[:120])))
        sys.exit(1)
