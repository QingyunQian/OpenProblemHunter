from kernel import *
def split(t,k=2):
    q,r=divmod(t,k)
    return (q,)*(k-r)+(q+1,)*r
def candidates(m):
    assert m>=16
    yield 93,F(13,2)*m*m-14*m-4-F(m%4*(4-m%4),2),split(m-4,4)
    yield 63,F(13,2)*m*m-12*m-F(149,2)-F(3,2)*((m-9)%2),split(m-9)
    c0=F(11*m,27)-3
    for c in {int(c0),int(c0)+1}:
        if 3<=c<=m-13:
            loss=F(9,2)*(c-c0)**2+F(5,6)*((m-7-c)%2)
            yield 90,F(533,81)*m*m-F(97,6)*m-F(61,2)-loss,split(m-7-c)+(c,)
    if m>=17:
        t=m-5
        loss=(F(0),F(19,12),F(5,3),F(19,12))[t%4]
        yield 109,F(79,12)*m*m-F(107,6)*m-F(27,4)-loss,sum((split(u) for u in split(t)),())
def best(m):
    rows=list(candidates(m))
    val=max(v for i,v,x in rows)
    return sorted((i,x) for i,v,x in rows if v==val),val
