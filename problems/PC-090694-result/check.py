def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
def partitions(w,n):
    if len(w)==n:
        if all(w.count(a)>1 for a in set(w)):yield w
        return
    for a in range(max(w,default=-1)+2):yield from partitions(w+[a],n)
count=0
for n in (2,4,6):
    for w in partitions([],n):
        free=[i for i,x in enumerate(w) if x in w[i+1:]]
        check(len(free)>=n//2 and (n-1) not in free)
        mod=4
        out=set()
        for trial in product(range(mod),repeat=len(free)):
            curr=1;sums={};key=[]
            for i,x in enumerate(w):
                t=trial[free.index(i)] if i in free else -sums[x]
                sums[x]=(sums.get(x,0)+t)%mod
                curr=(curr+t)%mod
                if i in free:key.append(curr)
            check(curr==1 and not any(sums.values()))
            out.add(tuple(key))
        check(len(out)==mod**len(free));count+=1
print('composite-grid closure and coordinate tests',count)
