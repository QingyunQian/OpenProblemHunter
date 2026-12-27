"""Independent certificate decoding and positivity in an event basis.

Only the 45 integers are shared. Use direct probabilities for each
binary output and exact rational Schur complements in reverse order.
"""
from itertools import product, combinations_with_replacement, permutations
from fractions import Fraction
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Assertions required")
coeffs = [15046785, 8305382, 3822133, 153059495, -152190336,
        -10446714, -18080306, -2943503, 132761802, 147849765,
        -140756691, -154987755, 1091686, -22411537, 15645582,
        29505860, -13468419, -5059026, 1214399, -12633470,
        -319700, -19107294, 14382959, -1771055, 187102752,
        -196182936, 201267831, -19448268, -46323662, 16192333,
        -14295623, -6451248, 4777228, 15478566, -33021929,
        49871431, 20342694, 34430739, 2784806, -22014524,
        -41846020, -6571011, -120140, -23105334, -27537352]
bits = tuple(product([0, 1],repeat=4))
alphabet = [a for a in bits if sum(a)%2==0]
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))
def observable(s,u,x):
    selected=[v for v,keep in zip(s,u) if keep]
    known=[v for v,keep in zip(x,u) if keep]
    ones=dot(known,selected)
    return (sum(s),sum(u),sum(selected),ones,sum(known)-ones)
def prob(a,b):
    ans=1
    for i,j in zip(a,b):
        ans*=861 if i==j else 139
    return ans # numerator, denominator N
N=1000**4
keys=sorted({observable(s,u,x) for s in bits[1:] for u in bits if sum(u)<3
             for x in alphabet})
assert len(keys)==len(coeffs)==45
d=dict(zip(keys,coeffs))
B=5*16*N
# Response to the indicator of output b. Pair x with pilot y and
# recover the short-mask coefficients by Walsh inversion.
H={}
for x,y in product(alphabet,repeat=2):
    diff=tuple(abs(i-j) for i,j in zip(x,y))
    for b in bits:
        row=[]
        for u in bits:
            if sum(u)>2:
                row.append(None)
            else:
                a=10**8
                for s in bits[1:]:
                    a+=(-1)**(dot(s,b)+dot(s,y))*d[observable(s,u,diff)]
                row.append(a*(B//(16*10**8)))
        value,rem=divmod((16*B//N)*prob(x,b)-sum(a for a in row if a!=None),5)
        assert rem==0
        H[x,y,b]=tuple(value if a is None else a for a in row)
        assert sum(H[x,y,b])*N==16*B*prob(x,b)
for x,y in product(alphabet,repeat=2):
    assert all(a==B for a in map(sum,zip(*(H[x,y,b] for b in bits))))
    for i,u in enumerate(bits):
        target=tuple(q for q,m in zip(x,u) if m)
        for v in alphabet:
            if tuple(q for q,m in zip(v,u) if m)==target:
                assert all(H[x,y,b][i]==H[v,y,b][i] for b in bits)
# Drop the all-zero outcome to remove constants.
count=0
for xyz in combinations_with_replacement(alphabet,3):
    M=[[0]*15 for _ in range(15)]
    for x,y,z in permutations(xyz):
        for i,a in enumerate(bits[1:]):
            M[i][i]+=16*B*B//N*prob(x,a)
            for j,b in enumerate(bits[1:]):
                M[i][j]-=dot(H[x,y,a],H[x,z,b])
    assert M==[list(col) for col in zip(*M)]
    while M:
        c=M.pop()
        assert c[-1]>0
        F=[Fraction(e,c[-1]) for e in c[:-1]]
        M=[[a-b*r[-1] for a,b in zip(r,F)] for r in M]
    count+=1
assert count==120
print("PASS: 120 exact positive gaps in the output-indicator basis, all means and masks")
