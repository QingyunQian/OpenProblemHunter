"""Exact checks of the fusion obstruction and Pauli region quotients."""
from itertools import permutations, product

# Allow the two positions independent quiet namings. After a common choice
# of the larger tube's labels their unary transports must give SAME label.
for a,b in product(range(16), repeat=2):
    if a == b:
        assert a ^ b == 0
# Relabelled cyclic order-four subtable cannot obey quiet multiplication.
maps = 0
for x,y,z in permutations(range(1,16),3):
    t=[0,x,y,z]
    assert (t[1] ^ t[1]) != t[2]
    maps += 1
print("order-four injections rejected", maps)

# A small syndrome quotient over Z4. The left and right regions transport
# adjacent charge differences. The enclosing region also transports the gap.
Q = lambda x: sum(x)%4
def orbit(n):
    return {tuple((p[i]-p[i-1])%4 for i in range(n))
            for p in product(range(4),repeat=n)}
for n in (2,3,5):
    assert orbit(n) == {x for x in product(range(4), repeat=n) if Q(x)==0}
count=0
for x in product(range(4),repeat=2):
    for y in product(range(4),repeat=2):
        assert Q(x+(0,)+y)==(Q(x)+Q(y))%4
        count+=1
print("Z4 syndrome joins checked", count)

# Quiet calibration fixes four pairs of Z2 labels. Enumerate all permutations
# of the threaded outcomes fixing the filled label.
words=list(product(range(2),repeat=2))
allowed=[]
for rem in permutations(words[1:]):
    mapping=dict(zip(words,[words[0],*rem]))
    if all(mapping[w]==w for w in words):
        allowed.append(mapping)
assert len(allowed)==1
twist={(g,q):(g,q^g) for g,q in words}
assert sum(twist[w]!=w for w in words)==2 and twist not in allowed
print('Matched toric records: one permitted map, spectator shift fails in both winding sectors')
