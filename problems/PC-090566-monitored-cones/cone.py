"""Explicitly audit the gate support and counts in the last h layers."""
from fractions import Fraction as F
def cone(L, h, offset):
    assert h<=L//2
    marked=set()
    for t in range(h):
        for i in range(1+(t+offset)%2,L,2):
            # positions i,i+1 on sites 1,...,L
            if abs(i-L//2)<=h-1-t:
                marked.add((t,i))
    reach=set()
    total=0
    for t in range(h):
        for i in range(1+(t+offset)%2,L,2):
            if (t,i) in marked or i in reach or i+1 in reach:
                marked.add((t,i))
                reach.update([i,i+1])
        total+=len(reach)
    assert total<=4*h*h
    cuts={L//2}
    count=0
    for t in reversed(range(h)):
        if all(c%2==(1+offset+t)%2 for c in cuts):
            assert all((t,c) in marked and 0<c<L for c in cuts)
            cuts={i for c in cuts for i in (c-1,c+1)}
            count+=1
    assert count>=h-1
    return total
if __name__=='__main__':
    for h in range(1,65):
        for L in (2*h,4*h,6*h):
            for o in range(2):
                m=cone(L,h,o)
        if h in (1,2,4,8,16,32,64): print(h,m,'<=',4*h*h)
