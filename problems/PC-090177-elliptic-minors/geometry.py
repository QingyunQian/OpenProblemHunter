"""Small exact checks of line signs and all-plus matrix divisibility."""
from collections import Counter
from itertools import combinations
def check(ok):
    if not ok: raise ArithmeticError('geometry')
def parity(n):return n.bit_count()%2
def q(v):return parity((v&31)&(v>>5))^(v&1)^((v>>5)&1)
def exp(v):return ((v&31)&(v>>5)).bit_count()
S=[v for v in range(1,1024) if not q(v)]
check(len(S)==495)
lines=Counter()
bad=Counter()
for u,v in combinations(S,2):
    w=u^v
    if w<=v or q(w):continue
    e=(exp(u)+exp(v)-exp(w)+2*parity((u>>5)&v))%4
    check(e in (0,2))
    lines.update((u,v,w))
    if e==2:bad.update((u,v,w))
check(len(lines)==495 and set(lines.values())=={119})
check(sum(lines.values())==3*19635)
check(sum(bad.values())==3*8020 and all(bad[v]%2==0 for v in S))
# Components are small exact integers. Accumulate as integer pairs instead.
A=[[[0,0] for j in range(32)] for i in range(32)]
for v in S+[0]:
    for j in range(32):
        h=(exp(v)+2*parity((v>>5)&j))%4
        A[j^(v&31)][j][h%2]+=1 if h<2 else -1
check(all(a%4==b%4==0 for row in A for a,b in row))
print('495 labels, 19635 lines, 119 through each point, 8020 all-plus violations')
print('PASS: even local violation counts and entrywise divisibility by 4')
