def rank(rows):
    piv={}
    for x in rows:
        while x:
            k=x.bit_length()-1
            if k not in piv:
                piv[k]=x
                break
            x^=piv[k]
    return len(piv)
for n in (3,7,15,31):
    def T(r): return r^((r>>1)|((r&1)<<(n-1)))
    def constraint(r):
        x=r
        for i in range(n): x=T(x)
        return x^r
    k=n-rank([constraint(1<<i) for i in range(n)])
    if k!=n-1: raise ArithmeticError
    print("triangular",n,k)
for n in (2,3,4,5):
    V=n**3
    F=[0,1,n,n*n]
    G=[0,1+n,n+n*n,n*n+1]
    def shift(a,b):
        return sum(((a//(n**i)+b//(n**i))%n)*n**i for i in range(3))
    def poly(a,P): return sum(1<<shift(a,b) for b in P)
    k=2*(V-rank([poly(a,F)|(poly(a,G)<<V) for a in range(V)]))
    if k<2: raise ArithmeticError
    print("cubic",n,k)
for n in (2,8,26):
    def transfer(v): return [(-v[j]-v[(j+1)%n])%3 for j in range(n)]
    for i in range(n):
        row=transfer([int(i==j) for j in range(n)])
        w=row
        for j in range(n): w=transfer(w)
        if row!=w: raise ArithmeticError("ternary")
    print("ternary torus",n,"transfer periodic on image")
