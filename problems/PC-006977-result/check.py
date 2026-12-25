def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations, product

H=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
check(all(sum(h[i] for h in H)==0 for i in range(3)))
check(all(sum(h[i]*h[j] for h in H)==4*(i==j)
          for i,j in product(range(3),repeat=2)))

def rank(S,b,c):
    blocks=[{i} for i in range(b+c)]
    for i,j in S:
        x=next(a for a in blocks if i in a)
        y=next(a for a in blocks if j+b in a)
        if x!=y:
            x.update(y)
            blocks.remove(y)
    return b+c-len(blocks)

# Rank at least max(b,c) without isolated vertices.
graphs=[]
for b,c in product((3,4),repeat=2):
    E=list(product(range(b),range(c)))
    for k in range(max(b,c),b*c+1):
        for S in combinations(E,k):
            if len({i for i,j in S})<b or len({j for i,j in S})<c:
                continue
            r=rank(S,b,c)
            if r<=4 and k>r:
                graphs.append((b,c,k,r))
                check((b,c,k,r)==(3,3,5,4))
                check(sorted(sum(i==x for i,j in S) for x in range(b))==[1,2,2])
check(len(graphs)==9)
print('cyclic supports',len(graphs),set(graphs))

P=set((x*z,x*w,y*z,y*w) for x,y,z,w in product([-1,1],repeat=4))
check(len(P)==8)
num=0
for a in product([-3,-2,-1,1,2,3],repeat=4):
    values={s:sum(i*j for i,j in zip(a,s)) for s in P}
    opt=[s for s in P if values[s]==max(values.values())]
    for x,y in combinations(opt,2):
        z=[i*(j-k) for i,j,k in zip(a,x,y)]
        check(any([z[0]+z[1],z[2]+z[3],z[0]+z[2],z[1]+z[3]]))
        num+=1
check(num>0)
print('pairs excluded by the kernel equation',num)
