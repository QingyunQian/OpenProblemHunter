def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
for n in range(1,9):
    a=tuple(range(n))
    b=tuple(range(n,2*n))
    r=tuple(range(2*n,3*n))
    choices=[a]
    for target in [r,b]:
        for i in range(n):
            choices.append(choices[-1][:i]+(target[i],)+choices[-1][i+1:])
    for x,y in zip(choices,choices[1:]):
        check(sum(u!=v for u,v in zip(x,y))==1)
        check(not (any(j<n for j in x) and any(n<=j<2*n for j in x)))
    for w in product([0,1],repeat=n):
        labels=w*3
        check(all(tuple(labels[i] for i in sel)==w for sel in choices))
print("all joint labels through 8 records preserved on the reserve paths")
