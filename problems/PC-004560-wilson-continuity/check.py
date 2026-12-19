def kernel(L):
    def advance(a):return a^(((a<<1)&((1<<L)-1))|(a>>(L-1)))
    piv={}
    for i in range(L):
        a=1<<i
        for _ in range(L):a=advance(a)
        a^=1<<i
        while a:
            j=a.bit_length()
            if j not in piv:piv[j]=a;break
            a^=piv[j]
    return L-len(piv)
for n in range(2,8):
    L=2**n
    result=kernel(L),kernel(L-1)
    if result!=(0,L-2):raise ArithmeticError
    print(L,L-1,result)

for L in (3,7,15,31):
    mask=(1<<L)-1
    for i in range(L):
        for j in range(i+1,L):
            k=next(k for k in range(L) if k not in (i,j))
            a=(1<<i)|(1<<k)
            start=a
            for _ in range(L):
                a^=((a<<1)&mask)|(a>>(L-1))
            if a!=start or ((a>>i)^(a>>j))&1!=1:raise ArithmeticError
    print("all off-diagonal row pairs have separating membranes",L)

# Anchor at site zero. Propagate entire arrays and verify the pairing
# and the triangle identity everywhere, including periodic seams.
for L in (3,7,15,31,63,127):
    mask=(1<<L)-1
    def nextrow(r):return r^((r<<1)&mask)^(r>>(L-1))
    for k in range(1,L):
        row=(1<<k)|1
        for j in range(1,L):
            if ((row>>j)&1)!=int(j==k):raise ArithmeticError
        first=row
        for y in range(L):
            u=nextrow(row)
            for x in range(L):
                if ((row>>x)^(row>>((x-1)%L))^(u>>x))&1:raise ArithmeticError
            row=u
        if row!=first:raise ArithmeticError
    print("anchored identity pairing and triangle checks",L,L-1)
# Discontinuous representation on a finite subsystem with an extra anchor.
for bits in range(1,8):
    def sign(state,x):
        return -1 if (state.bit_count() if x==bits else state>>x)&1 else 1
    for state in range(1<<bits):
        for x in range(bits+1):
            for y in range(bits):
                if sign(state^(1<<y),x)*sign(state,x)!=(-1 if x in (y,bits) else 1):
                    raise ArithmeticError
print("finite subset representation and anchor sign verified through seven pairs")
