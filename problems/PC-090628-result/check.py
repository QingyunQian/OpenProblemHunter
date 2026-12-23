def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations, permutations, product
def move(x,pair):
    i,j=pair
    if x[i]==x[j]: return None
    y=list(x)
    y[i],y[j]=y[j],y[i]
    return tuple(y)
def count(x,bonds,target):
    out=0
    for seq in product(bonds,repeat=3):
        y=x
        for p in seq:
            y=move(y,p)
            if y is None: break
        out+=y==target
    return out
for x in product(range(2),repeat=4):
    if sum(x)==2:
        pairs=list(combinations(range(4),2))
        check(sum(move(x,b)!=None for b in pairs)==4)
        check(count(x,pairs,x)==8)
x=(0,1)*3
check(count(x,[(i,(i+1)%6) for i in range(6)],x[::-1])==12)
print("All six ice words and alternating ring, multiplicities 4, 8 and 12 verified")
