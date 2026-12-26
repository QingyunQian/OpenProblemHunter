"""Small exact algebra checks for PC-2571. No asymptotics are inferred."""
from itertools import product
from collections import Counter, defaultdict
from fractions import Fraction as F


def test(cells, t):
    # Integer primal coordinates. Dual (i,j) abbreviates (i+1/2,j+1/2).
    # Put + on exterior neighbours with i <= 0, and - on the others.
    edge = sorted({tuple(sorted((v, (v[0]+i, v[1]+j)))) for v in cells
                   for i, j in ((0,1), (1,0), (0,-1), (-1,0))})
    dual = []
    for (x,y), (u,v) in edge:
        assert u-x+v-y == 1
        dual.append(((x,y), (x-(v-y), y-(u-x))))
    nodes = sorted(set(sum(dual, ())))
    m = len(edge)
    assert len(nodes)-m+len(cells) == 1
    ends = {}
    spin = {}
    for plus in [False, True]:
        w = H = H2 = 0
        for signs in product([-1,1], repeat=len(cells)):
            s = dict(zip(cells, signs))

            def val(z):
                return s.get(z, 1 if plus or z[0] <= 0 else -1)

            en = [val(a)*val(b) for a,b in edge]
            h = sum(en)
            f = t ** ((m+h)//2)
            w += f
            H += f*h
            H2 += f*h*h
            odd = Counter(z for i,pair in enumerate(dual) if en[i]<0 for z in pair)
            marked = sorted(z for z in odd if odd[z]%2)
            assert len(marked)==(0 if plus else 2)
            assert ends.setdefault(plus,marked)==marked
        spin[plus] = w, F(H,w), F(H2,w)-F(H,w)**2

    a,b = ends[False]
    W = A = N = N2 = AN = 0
    first = defaultdict(int)
    for mask in range(1<<m):
        lab = {z:i for i,z in enumerate(nodes)}
        on = [i for i in range(m) if mask & (1<<i)]
        for i in on:
            u,v = dual[i]
            l,r = lab[u],lab[v]
            for z in lab:
                if lab[z] == l:
                    lab[z] = r
        n = len(on)
        f = 2**(n+len(set(lab.values()))) * (t-1)**(m-n)
        W += f
        N += n*f
        N2 += n*n*f
        if lab[a]==lab[b]:
            A += f
            AN += n*f
        for i in on:
            first[i] += f
    assert F(A,W)==F(spin[False][0],spin[True][0])
    assert (spin[False][1]-spin[True][1])/2 == -F(t,t-1)*(F(AN,A)-F(N,W))
    p = F(t-1,t)
    q = [F(first[i],W) for i in range(m)]
    offdiag = F(N2,W)-F(N,W)**2 - sum(x*(1-x) for x in q)
    diagonal = sum(1-(2*(1-x)/p-1)**2 for x in q)
    assert spin[True][2]==diagonal+4*offdiag/p**2
    print(len(cells),m,t,F(A,W),spin[True][2])


print("cells bonds exp(2beta) dual_connection plus_energy_variance")
for shape in [[(0,0),(1,0),(0,1)], [(0,0),(1,0),(1,1),(2,1)]]:
    for t in (2,3,5):
        test(shape,t)
print("All partition ratios, logarithmic derivatives and variances agree.")
