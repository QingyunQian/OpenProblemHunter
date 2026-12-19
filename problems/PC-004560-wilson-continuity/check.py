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
