"""Independent check of a finite seed and small regular lift. Standard Python."""
from itertools import combinations
from fractions import Fraction
def circ(n,steps):
    return [{(i+s)%n for s in steps}|{(i-s)%n for s in steps} for i in range(n)]
def valid(g):
    return all(i not in v and all(i in g[j] and not(v&g[j]) for j in v)for i,v in enumerate(g))
def profile(g):
    n=len(g)
    count=[0]*(n+1)
    adj=[sum(1<<i for i in a) for a in g]
    def extend(mask,k):
        count[k]+=1
        while mask:
            v=mask&-mask
            mask^=v
            extend(mask&~adj[v.bit_length()-1],k+1)
    extend((1<<n)-1,0)
    while not count[-1]:count.pop()
    return count
def ratio(c):
    return Fraction((len(c)-1)*sum(c),sum(i*t for i,t in enumerate(c)))
def example():
    for k in (4,5,3,6):
        for a in combinations(range(2,18),k-1):
            jumps=(1,)+a
            g=circ(35,jumps)
            if not valid(g):continue
            c=profile(g)
            if ratio(c)==Fraction(197136,137585):
                print('jumps, profile, ratio:',jumps,c,ratio(c))
                assert len(c)==9
                return
    raise AssertionError('no seed')
def lift(H,F,L):
    h=len(H);m=len(F);r=len(F[0]);D=L+r
    assert valid(H) and valid(F) and all(len(t)==r for t in F)
    # Distinct vertex groups indexed by (v,j), core first.
    idx={};out=[]
    for v in range(h):
        for j in range(m):
            for a in range(L+D-len(H[v])):
                idx[v,j,a]=len(out);out.append(set())
    def edge(i,j):
        out[idx[i]].add(idx[j]);out[idx[j]].add(idx[i])
    for v,j,a in idx:
        if a<L:
            for w in H[v]:edge((v,j,a),(w,j,a))
            for b in range(L,L+D-len(H[v])):edge((v,j,a),(v,j,b))
        else:
            for k in F[j]:edge((v,j,a),(v,k,a))
    assert valid(out) and all(len(t)==D for t in out)
    print('lift order, regular degree:',len(out),D)
    return out
if __name__=='__main__':
    example()
    for H in [[{1},{0,2},{1}],circ(5,[1]),circ(35,[1,7,11,16])]:
        assert valid(H)
        lift(H,circ(5,[1]),9)
