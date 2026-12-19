cat > check.py <<'PY'
"""Exact finite tests of deterministic trail extraction, residual weights and torus duality."""
from itertools import combinations
from collections import Counter
L=3;N=L*L
def vertex(i,j):return (i%L)*L+j%L
def edge(i,j,k):return 2*vertex(i,j)+k
E=[(vertex(i,j),vertex(i+(k==0),j+(k==1))) for i in range(L) for j in range(L) for k in range(2)]
inc=[[edge(i,j,0),edge(i,j,1),edge(i-1,j,0),edge(i,j-1,1)] for i in range(L) for j in range(L)]
D=[(vertex(i,j),vertex(i-(k==1),j-(k==0))) for i in range(L) for j in range(L) for k in range(2)]
edges=frozenset(range(2*N))
def clusters(active,B):
    parent=list(range(N))
    def root(i):
        while i!=parent[i]:i=parent[i]
        return i
    for a in active:
        u,v=B[a];parent[root(u)]=root(v)
    return len({root(i) for i in range(N)})
def sources(F):
    return frozenset(i for i,r in enumerate(inc) if sum(e in F for e in r)%2)
def travel(F,start,ban=frozenset()):
    e=start;v=E[e][1];trail=[start];seen={e}
    while True:
        order=inc[v]; partner=order[order.index(e)^1]
        assert partner not in ban or partner not in F
        picked=None
        for f in [partner]+[g for g in order if g not in (e,partner)]:
            if f in seen and not (f==start and v==E[start][0]):continue
            if f in ban:continue
            seen.add(f)
            if f in F:
                picked=f
                break
        assert picked!=None
        if picked==start:break
        trail.append(picked);v=sum(E[picked])-v;e=picked
    return tuple(trail),frozenset(seen)
even=[]
top=Counter()
for bits in range(1<<(2*N)):
    F=frozenset(i for i in edges if bits>>i&1)
    # h = k(F)-|V|+|F|-k(F dual complement)+1
    h=clusters(F,E)-N+len(F)-clusters(edges-F,D)+1
    assert h in (0,1,2)
    top[h]+=1
    if not sources(F):even.append(F)
print('torus ranks',sorted(top.items()))
print('even sets',len(even))
seen=Counter()
for F in even:
    for first in F:
        a,A=travel(F,first)
        seen[a,A]+=1
        for second in F-A:
            assert travel(F-A,second,A)[0]==travel(F,second)[0]
for (a,A),count in seen.items():
    assert count==sum(not G&A for G in even)
print('complete marked histories',len(seen),'all residual completions and second trails agree')
assert len(even)==1024
print('PASS')
PY
python3 -IB check.py
