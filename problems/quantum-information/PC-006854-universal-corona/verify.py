"""Small independent diagnostics for the nested construction. Python 3.10+."""
from itertools import combinations, product


def require(value, label):
    if not value:
        raise ValueError(label)


def bits(mask):
    while mask:
        m = mask & -mask
        yield m.bit_length() - 1
        mask ^= m


def packing_example():
    # Explicit admissible C_15. Take the 15-cycle graph-state generators
    # K_i = X_i Z_{i-1} Z_{i+1}. Use the 14 checks K_i K_{i+1}.
    n = 15
    k = [(1 << i, (1 << ((i - 1) % n)) | (1 << ((i + 1) % n))) for i in range(n)]
    stab = [(x ^ y, z ^ w) for (x, z), (y, w) in zip(k, k[1:])]
    require(len(stab) == n - 1, "rank by path edges")
    def commutes(a, b):
        return ((a[0] & b[1]) ^ (a[1] & b[0])).bit_count() % 2 == 0
    require(all(commutes(a, b) for a, b in product(k, repeat=2)), "graph commutation")
    checks = 0
    for size in (1, 2):
        for where in combinations(range(n), size):
            for labels in product((1, 2, 3), repeat=size):
                p = tuple(sum(1 << j for j, t in zip(where, labels) if t & mask)
                          for mask in (1, 2))
                require(not all(commutes(p, g) for g in stab), "small normalizer")
                checks += 1
    # All K_i commute with the checks. Their odd X parity rules out membership.
    require(all((x | z).bit_count() == 3 and x.bit_count() % 2 == 1 for x, z in k),
            "weight-three logical")
    require((3 * 6**6)**2 < 2**11 * 5**10, "entropy exponent")
    print("C_15 nonidentity weight <=2 tested", checks, "distance 3")


def teleportation():
    # Exact Gaussian integer amplitudes, common factors of sqrt(2) omitted.
    # E = Steane isometry. D = S H. V = U E D^dagger, where U is a
    # physical product of S^r X^f. The resource is (I x U E) |Bell>.
    evals = [sum(((i & t).bit_count() % 2) << (i - 1) for i in range(1, 8))
             for t in range(8)]
    lines = [127 ^ s for s in evals[1:]]
    phase = (1, 1j, -1, -1j)
    count = order_failures = 0
    for sign in (0, 53):
        for tilt in (0, 1):
            r = [(tilt * (i + 1)) % 4 for i in range(7)]

            def u_e(amplitudes):
                state = [0] * 128
                for bit, value in enumerate(amplitudes):
                    for codeword in evals:
                        y = codeword ^ (127 * bit) ^ sign
                        state[y] += value * phase[sum(r[i] for i in bits(y)) % 4]
                return state

            bell = [u_e((1, 0)), u_e((0, 1))]
            for p, q in product(lines, repeat=2):
                if p == q:
                    continue
                require((p & q).bit_count() == 1, "one common site")
                z = next(bits(p & q))
                left = list(bits(p ^ (1 << z)))
                right = list(bits(q ^ (1 << z)))
                require(set(left).isdisjoint(right), "overlapping arcs")

                def correct(before, a, b, reversed_order=False):
                    # Apply the local controls on the two disjoint arcs.
                    # The terminal tile sees both and applies P before Q.
                    after = [0] * 128
                    for y, amp in enumerate(before):
                        if amp == 0:
                            continue
                        t = y
                        if b:
                            for i in left + [z]:
                                amp *= phase[(r[i] * (-1 if t >> i & 1 else 1)) % 4]
                                t ^= 1 << i
                        if a:
                            for i in right + [z]:
                                w = y if reversed_order and i == z else t
                                if ((w ^ sign) >> i) & 1:
                                    amp = -amp
                        after[t] += amp
                    return after

                for basis in range(2):
                    # D^dagger = H S^dagger.
                    source = (1, 1) if basis == 0 else (-1j, 1j)
                    target = u_e(source)
                    for a, b in product(range(2), repeat=2):
                        # CNOT sends (x,h) to (x,h xor x), H contributes (-1)^(ax).
                        before = [sum(source[x] * (-1)**(a*x) * bell[b ^ x][y]
                                      for x in range(2)) for y in range(128)]
                        require(correct(before, a, b) == target, "coherent teleportation")
                        wrong = correct(before, a, b, True)
                        require((wrong != target) == (a == b == 1), "order control")
                        order_failures += wrong != target
                        count += 1
    print("coherent birth exact branch comparisons", count, "wrong-order failures", order_failures)


def schedule():
    # Artificial small level lengths include an identity, an excursion and an H.
    a = [0, 8, 21, 45, 77, 125, 264]
    slots = list(range(a[1] + 1))
    tested = 0

    def inspect(r, full):
        nonlocal tested
        things = set(slots)
        require(min(slots) >= a[r] and max(slots) <= a[r + 2], "range")
        require(things == set(range(min(slots), max(slots) + 1)), "hole")
        require(set(range(a[full], a[full + 1] + 1)) <= things, "incomplete level")
        tested += 1

    for r in range(len(a) - 2):
        inspect(r, r)
        for j in range(a[r+1]+1, a[r+2]+1):
            slots.append(j)
            inspect(r, r)
        for j in range(a[r], a[r+1]):
            for i in range(len(slots)):
                if slots[i] == j:
                    slots[i] += 1
                    inspect(r, r + 1)
        require(sorted(slots) == [a[r+1]] * (1 + a[r+1]) +
                list(range(a[r+1]+1, a[r+2]+1)), "checkpoint")
    print("occupied-interval schedule checks", tested)


def gates():
    for n in range(2, 1025):
        to = list(range(n))
        for start in (0, 1):
            for i in range(start, n - 1, 2):
                to[i], to[i+1] = to[i+1], to[i]
        pos = [0]*n
        for j, original in enumerate(to):
            pos[original] = j
        cycle = list(range(0, n, 2)) + list(range(1, n, 2))[::-1]
        require([pos[v] for v in cycle] == cycle[1:] + [0], "cycle")
    # P H P H P = (1+i) H_raw / 2 with H_raw the unnormalized Hadamard.
    def raw_h(v):
        return v[0] + v[1], v[0] - v[1]
    def s(v):
        return v[0], 1j*v[1]
    for v in ((1, 0), (0, 1)):
        require(s(raw_h(s(raw_h(s(v))))) == tuple((1+1j)*x for x in raw_h(v)), "H")
    print("matching cycles 2..1024 and selective H identity passed")


if __name__ == "__main__":
    packing_example()
    teleportation()
    schedule()
    gates()
    print("PASS")

# CSS seed and a support budget for approximate Hadamard.
from functools import reduce
from operator import xor
oddcoset=[sum(((x & a).bit_count()+1)%2 for x in range(1,16)) for a in range(16)]
zwords=[s for s in range(1,1<<15) if s.bit_count()%2 and
        reduce(xor,(j+1 for j in range(15) if s>>j & 1),0)==0]
require(min(oddcoset)==7 and min(x.bit_count() for x in zwords)==3,'directional distances')
for m in range(2,81):
    l=0
    while (3**m << l)<7**m:l+=1
    require((3**m << (l-1))<7**m<=(3**m << l),'support budget')
print('CSS distances and word ceilings checked for levels 2..80')
