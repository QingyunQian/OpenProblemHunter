"""Finite overlap and circuit tests used in PC-15009. SPDX-License-Identifier: Apache-2.0"""
from collections import deque

def acyclic(graph, keep):
    indegree = {u:0 for u in keep}
    for u in keep:
        for v in graph[u] & keep:
            indegree[v] += 1
    queue = deque(u for u in keep if indegree[u] == 0)
    count = 0
    while queue:
        u = queue.popleft()
        count += 1
        for v in graph[u] & keep:
            indegree[v] -= 1
            if indegree[v] == 0:
                queue.append(v)
    return count == len(keep)

def meets(a,b,n):
    return (a-b)%n in (0,1,n-1)

def inspect(n, coarse, shift):
    # Closed equal arcs of the circle. Translation by shift/n gives three
    # possible target cells due to the two endpoints.
    assert n % coarse == 0
    cells = range(n)
    graph = [{(i+shift+e)%n for e in (-1,0,1)} for i in cells]
    thick = [{(i+shift+e)%n for e in range(-3,4)} for i in cells]
    p = lambda i:i//(n//coarse)
    close = all(meets(p(v),p(w),coarse)
                for i in cells for j in ((i+e)%n for e in (-1,0,1))
                for v in graph[i] for w in graph[j])
    visits = all(acyclic(thick, {u for u in cells if not meets(p(u),i,coarse)})
                 for i in range(coarse))
    return close, visits

for n in (256,512):
    for c,shift,want in ((8,n//8,True),(64,n//8,False),(8,0,False)):
        close, visits = inspect(n,c,shift)
        assert close and visits == want
        print(f"fine={n}, coarse={c}, shift={shift}/{n}: single-valued test={close}, circuit test={visits}")
# Boundary ambiguity can hide a fixed point if only raw edges are tested.
g = [{1},{2},{3},{0}]
assert acyclic(g,{0,1,2})
g[0].add(0)
assert not acyclic(g,{0,1,2})
print("A loop added by contact can change the acyclicity test.")
