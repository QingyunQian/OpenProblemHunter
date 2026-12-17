from fractions import Fraction as Q
def bounds(E,W,D,n):
    R=2*n+1
    def moment(p):
        return Q(abs(sum(w*(e if p!=5 else abs(e))**p for w,e in zip(W,E))),D**(p+1)*R**(p-1))
    B=moment(1)+moment(3)+moment(5)
    tail=4*B*B*(Q(1,R**4)+Q(1,6*R**3))
    scale=10**19
    L=U=0
    for r in range(1,R,2):
        z=r*D
        A=C=0
        P=1
        for e,w in zip(E,W):
            d=z*z+e*e
            A=A*d+w*P
            C=C*d+w*P*e
            P*=d
        num=(2*C*P)**2
        den=(P*P+(z*A)**2+C*C)**2
        L+=scale*num//den
        U+=scale*num**2//den**2
    return Q(3*U,2)/(L+n+scale*tail)-1, Q(3,2)*(U+n+scale*tail)/L-1

D = 10**6
E = [12000000, -47638222, 116123316, -239965535, 450506436, -791874317, 1324980635, -2132068095, 3321398739, -5020372131, 7351508052, -10468989534, 14408172468, -19638082350, 26719602180, -31862287456, 38239489929]
W = [16522095, 31064934, 58454741, 102509105, 170173420, 270750448, 416062213, 620556479, 902652987, 1277924189, 1710063450, 2090041606, 2136318742, 1762184412, 1479096617, 911580431, 183408882]

if __name__ == '__main__':
    if not (len(E)==len(W)==17 and min(W)>0):
        raise ValueError("invalid contact data")
    a,b=bounds(E,W,D,2**18)
    if not Q('0.0206399051') < a < b < Q('0.0206399055'):
        raise ArithmeticError('lower certificate failed')
    print('34 orbitals, 262144 terms, exact endpoints rounded out in 1e-14 units')
    print(int(a*10**14),int(b*10**14)+1)
    print('PASS: 0.0206399051 < alpha < 0.0206399055')
