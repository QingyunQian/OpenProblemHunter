def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
def space(a,b):return (a[0]-b[0])*(a[1]-b[1])<0
for A,B,x,y in [((0,2),(2,0),(0,1),(1,0)),((2,0),(0,2),(2,-1),(0,3))]:
    check(all(space(*p) for p in [(A,B),(x,B),(y,A),(x,y)]))
for T in [4,10,100,1000]:
    for u,t in product([.49,0,-T,-20*T],[-T-.01,-T-.99]):
        check(space((u,2*t-u),(2,-4*T)))
print("two witness configurations and four slab-separation scales")
