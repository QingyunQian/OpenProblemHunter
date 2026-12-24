def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations_with_replacement
for n in range(3,10):
    for h in range(1,9):
        choices=[a for a in combinations_with_replacement(range(h+1),n) if sum(a[:2])>=h]
        cut=min(map(sum,choices))
        # On the cycle, deletion of the k cheapest edges gives the tightest k-block test.
        tree=min(sum(a) for a in choices if all(sum(a[:k])>=h*(k-1) for k in range(2,n+1)))
        check(cut==h//2+(n-1)*((h+1)//2) and tree==h*(n-1))
    print(n,"all h=1..8 passed")
