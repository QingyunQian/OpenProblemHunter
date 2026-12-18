from collections import deque
for L in (2,3):
    edges=[]
    for y in range(L):
        for x in range(L):
            i=x+L*y
            for j,p in (((x+1)%L+L*y,int(x==L-1)),(x+L*((y+1)%L),2*int(y==L-1))):
                edges.append(((1<<i)|(1<<j),p))
    seen={(0,0)}
    q=deque(seen)
    while q:
        s,z=q.popleft()
        for k,(mask,p) in enumerate(edges):
            if k and (s&mask).bit_count()!=1:continue
            v=(s^mask,z^p)
            if v not in seen:seen.add(v);q.append(v)
    if len(seen)!=4*(2**(L*L-1)):raise ArithmeticError
    print(L,len(seen))
