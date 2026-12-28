"""Exact cut test for six-party seeds, plus the local orbit count."""
import itertools
def edge(i,j):
    return int(i!=j and (5 in (i,j) or (i-j)%5 in (1,4)))
def det(m):
    (a,b,c),(d,e,f),(g,h,k)=m
    return a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)
for s in itertools.combinations(range(6),3):
    val=det([[edge(i,j) for j in range(6) if j not in s] for i in s])
    print(s,val)
    assert val%2 and val%3
print("dimension bound",5*max((2-1)*(3**2-1),(3-1)*(2**2-1)))
