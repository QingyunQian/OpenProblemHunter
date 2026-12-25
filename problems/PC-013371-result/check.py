def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product,combinations
# Exhaustively compare observed moral-ancestral connectivity, including
# all switch placements and permanent cuts on three ordered variables.
def graph(case,extra):
    g={'H':set()}
    for i,c in enumerate(case):
        g[i]=set() if c==0 else {'H',*range(i)}
        if c==2:
            g['s'+str(i)]=set()
            g[i].add('s'+str(i))
        if c and extra:
            g[i].update('s'+str(j) for j in range(i) if case[j]==2)
    return g
def connected(g,x,y,Z):
    A={x,y}|Z
    for _ in range(len(g)):A|=set().union(*(g[v] for v in A))
    reach={x}
    for _ in range(len(g)):
        for v in A:
            family=({v}|g[v])-Z
            if family&reach:reach|=family
    return y in reach
count=0
for pattern in product(range(3),repeat=3):
    g,h=[graph(pattern,t) for t in (0,1)]
    V=list(set(g)-{'H'})
    for x,y in combinations(V,2):
        free=[v for v in V if v not in (x,y)]
        for mask in range(1<<len(free)):
            Z={z for i,z in enumerate(free) if mask>>i&1}
            check(connected(g,x,y,Z)==connected(h,x,y,Z))
            count+=1
print(count,"augmented observed separation queries agree")
