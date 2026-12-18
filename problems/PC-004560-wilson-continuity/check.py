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
