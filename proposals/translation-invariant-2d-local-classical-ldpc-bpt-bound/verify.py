"""Rule 90, finite cylinder and open time. Exhaustive only at these sizes."""
for L in range(3,14):
    mask=(1<<L)-1
    def update(x):
        return (((x<<1)&mask)|(x>>(L-1)))^((x>>1)|((x&1)<<(L-1)))
    def weight(x):
        w=0
        for _ in range(L):w+=x.bit_count();x=update(x)
        return w
    d=min(weight(x) for x in range(1,1<<L))
    print(L,d)
    if L%2:print("fixed x0=0", L,min(weight(x) for x in range(2,1<<L,2)))
    if L%2==0:
        alt=sum(1<<i for i in range(0,L,2))
        assert update(alt)==0 and weight(alt)==L//2 and d<=L//2

# All horizontal equality checks. Restriction loses the last row.
for L in range(3,13):
    word=((1<<L)-1)<<(L*(L-1))
    assert all(((word>>i)^(word>>(i+1)))&1==0 for i in range(L*L) if i%L<L-1)
    assert word.bit_count()==L and word&((1<<(L*(L-1)))-1)==0
print("Open horizontal repetition: boundary word and restriction passed")
