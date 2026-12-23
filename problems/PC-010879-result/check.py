def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import permutations, product
G=list(permutations(range(3)))
def mul(a,b):return tuple(a[i] for i in b)
def inv(a):return tuple(a.index(i) for i in range(3))
def diff(a,b):return mul(inv(a),b)
E=[(i,(i+1)%4) for i in range(4)]
for f in product(G,repeat=4):
    v=[diff(f[0],x) for x in f]
    new=[mul(x,inv(y)) for x,y in zip(f,v)]
    check(len(set(new))==1)
    for i,j in E:check(diff(f[i],f[j])==diff(v[i],v[j]))
# Enumerate minimal cuts in a 3 by 3 box.
E=[(i,j)for i in range(9)for j in range(i+1,9)if j-i==3 or (j-i==1 and i//3==j//3)]
def reach(S,adj):
    seen={min(S)}
    for _ in S:seen|={v for v in S if any(adj(u,v) for u in list(seen))}
    return seen==S
squares=[{i,i+1,i+3,i+4} for i in (0,1,3,4)]
num=0
for bits in range(1,511):
    S={i for i in range(9) if bits>>i&1}
    T=set(range(9))-S
    if all(reach(A,lambda i,j:tuple(sorted((i,j))) in E) for A in (S,T)):
        cut={e for e in E if len(S.intersection(e))==1}
        check(reach(cut,lambda e,f:any(set(e+f)<=sq for sq in squares)))
        num+=1
print("S3 ordered erasures",len(G)**4,"connected oriented cuts",num)
