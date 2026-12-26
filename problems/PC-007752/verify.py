"""Exhaust the marked top-row sectors. No floating point."""
from itertools import product
from collections import defaultdict


def allowed_letters(k):
    for ops in product('ab', repeat=k):
        yield ''.join(ops)
    for i in range(k):
        for ops in product('ab', repeat=i):
            for tag in 'AB':
                yield ''.join(ops)+tag*(k-i)


def neighbors(w):
    # Each replacement is reversible. Include both directions.
    moves = [('xy','yx'),('ab','ba'),('xMa','yMb')]
    moves += [(c+a+d,c+a.upper()+d) for c in 'Mab' for a in 'ab'
              for d in ('R',a.upper())]
    for a, b in moves:
        for s, t in [(a,b),(b,a)]:
            for i in range(len(w)-len(s)+1):
                if w.startswith(s,i):
                    yield w[:i]+t+w[i+len(s):]


def dim(p, k):
    nodes = {''.join(u)+'M'+v+'R' for u in product('xy',repeat=p)
             for v in allowed_letters(k)}
    graph = defaultdict(set)
    killed = set()
    for w in nodes:
        if 'xMB' in w or 'yMA' in w:
            killed.add(w)
        for z in neighbors(w):
            if z not in nodes:
                killed.add(w)
            else:
                graph[w].add(z)
    result = 0
    left = set(nodes)
    while left:
        comp = {left.pop()}
        stack = list(comp)
        while stack:
            for w in graph[stack.pop()]:
                if w in left:
                    left.remove(w)
                    comp.add(w)
                    stack.append(w)
        result += not comp.intersection(killed)
    return result


if __name__ == "__main__":
    for k in range(1,6):
        values = [dim(p,k) for p in range(k+3)]
        print("k",k,"dimensions for p=0,...,k+2",values)
        if values != [max(0,k-p+1) for p in range(k+3)]:
            raise ArithmeticError("rank mismatch")
