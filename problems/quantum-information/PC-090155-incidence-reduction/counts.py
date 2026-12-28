"""Integer checks for the path-counting estimates. Python 3.10+, no packages."""
from itertools import product


def require(flag, msg):
    if not flag:
        raise ValueError(msg)


scores = set()
for a, b in product((2, 3, 4), repeat=2):
    for lost in range(a+1):
        gained = b-a+lost
        if gained < 0 or lost+gained > (2 if max(a,b)==4 else 3):
            continue
        for new in range(gained+1):
            cost = (lost + gained) if new else 0
            net = 4*new-cost-b
            if net >= 0:
                scores.add((a, b, lost+gained, new, net))
require(scores == {(2,2,2,1,0), (2,3,1,1,0), (2,3,3,2,2), (2,4,2,2,2)},
        "transition list")
print("nonnegative transitions (old, new size, changes, first uses, score)", sorted(scores))
require(500+4*500+19+4*1519*4*7 < 10**6-8, "forest count")
require(2*117*(6+3167*16) < 3*(10**8-8), "chain count")

cases = 0
for s, b, c in product(range(5), repeat=3):
    degree = s+b+c
    if degree < 1 or degree > 4 or (s+2*b+3*c) % 2:
        continue
    t = (s+2*b+3*c)//2
    if t == 1:
        continue
    for chains in range(b+1):
        if chains == degree or ((s,b,c) == (0,2,0) and chains):
            continue
        for loops in range(s//2+1):
            if s and loops*2 == s and c == 0 and b == chains:
                continue
            bound = 8-2*degree-3*t+3*chains+s+loops
            if (s,b,c) == (2,1,0) and chains == 1:
                bound -= 2  # after the special reduction or a strict saving
            require(bound <= -1, (s,b,c,chains,loops,bound))
            cases += 1
print("remaining junction budgets tested", cases)
for s, b, c in product(range(5),range(5),range(1,5)):
    if s+b+c<=4:
        cost = 8-2*(s+b+c)-3*((s+2*b+3*c+1)//2)+3*b+s+s//2
        require(cost<=0 and (cost!=0 or (s,b,c)==(0,0,1)), "CSS multiplicity")
print("PASS")
