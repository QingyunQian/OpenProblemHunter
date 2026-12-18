from itertools import combinations


def basis(d):
    for j in range(d):
        yield [int(i==j) for i in range(d)]
    for i,j in combinations(range(d),2):
        for z in (1,1j):
            v=[0]*d
            v[i],v[j]=1,z
            yield v


for d in range(3,13):
    piv={}
    for v in basis(d):
        row=[int(abs(x)**2) for x in v]
        for i,j in combinations(range(d),2):
            z=v[i]*v[j].conjugate()
            row+=[int(z.real),int(z.imag)]
        # Exact GF(2) rank of integer real-coordinate columns implies real rank.
        m=sum((x%2)<<k for k,x in enumerate(row))
        while m:
            k=m.bit_length()-1
            if k not in piv:
                piv[k]=m
                break
            m^=piv[k]
    if len(piv)!=d*d or d*d<=2*d:
        raise ArithmeticError
    print("dimension",d,"rank",len(piv),"omitted at least",d*d-2*d)
