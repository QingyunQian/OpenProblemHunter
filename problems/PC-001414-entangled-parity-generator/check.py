from itertools import combinations
for n in (1,2,3):
    size=4**n
    rows=[]
    for v in range(1,size):
        c=sum(((v>>(2*i))&3)==3 for i in range(n))
        rows.append([((v&y).bit_count()+c)%2 for y in range(size)])
    for u,v in combinations(rows,2):
        if sum(x!=y for x,y in zip(u,v))*2!=size:raise ArithmeticError
    print(n,len(rows),"pairwise TV 1/2")
