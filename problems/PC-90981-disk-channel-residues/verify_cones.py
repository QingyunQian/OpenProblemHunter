"""Exact rational checks for the three open words in Theorem 3.1(2).
Run with plain Python 3, without optimization so assertions are active.
"""
from fractions import Fraction as R

s = R('1.732050807568')
a = R('0.08427225460')
d = R('0.00000000001')
assert s*s < 3 < (s+d)**2
e0, e1 = R('0.95')-(s+d)/2, R('0.95')-s/2
assert 0 < e0 < e1 < 1
assert a*a*(1-e0**2) < e0**2
assert (a+d)**2*(1-e1**2) > e1**2

def eye(n):
    return [[R(i == j) for j in range(n)] for i in range(n)]

def add(*terms):
    return [sum(row) for row in zip(*terms)]

def scale(c, v):
    return [c*x for x in v]

def transpose(A):
    return list(map(list, zip(*A)))

def matmul(A, B):
    return [[sum(a*b for a, b in zip(r, c)) for c in zip(*B)] for r in A]

def inverse(A):
    m = len(A)
    aug = [r+v for r,v in zip(A, eye(m))]
    for j in range(m):
        i = next(i for i in range(j, m) if aug[i][j])
        aug[i], aug[j] = aug[j], aug[i]
        aug[j] = scale(1/aug[j][j], aug[j])
        for i in range(m):
            if i != j:
                aug[i] = add(aug[i], scale(-aug[i][j], aug[j]))
    return [r[m:] for r in aug]

def matrices(word):
    it = iter(eye(2*sum(word)+3))
    rows = []
    def peak():
        x, h, g = next(it), next(it), next(it)
        slack = add(g, scale(-s, add(x,h)))
        rows.extend([h,slack])
        price = add(scale(R(1,2),add(g,scale(a,x))),scale(a/(100*(a+s)),slack))
        return x, h, g, price
    x,h,g,cost = peak()
    for k in word:
        if k == 3:
            z,q,r = next(it),next(it),next(it)
            j,w,f,psi = peak()
            rows.extend([z, add(q,g,scale(a,x),scale(-a,z)),
                         add(q,r,scale(-a,h),scale(a,j)),
                         add(r,scale(-s,add(z,j))), add(r,f)])
            cost = add(cost,q,r,f)
        elif k == 5:
            z,v,u,m,n,o,r = (next(it) for _ in range(7))
            j,w,f,psi = peak()
            rows.extend([z,v,u,add(m,g,scale(a,x),scale(-a,z)),
                         add(m,n),add(n,o),add(o,r,scale(a,j),scale(-a,v)),
                         add(r,scale(-s,add(u,j))),add(r,f)])
            cost = add(cost,m,n,o,r,f)
        elif k == 2:
            q = next(it)
            j,w,f,psi = peak()
            rows.extend([add(q,scale(-s,add(h,j))),add(q,g),add(q,f)])
            cost = add(cost,q,f)
        else:
            raise ValueError(k)
        x,h,g = j,w,f
    assert next(it,None) is None
    return rows, add(cost,scale(-1,psi))

weights = {
    (3,): [4213613,46397,4213613,2386333,8427225,50000000,50000000,2432730,47567270],
    (3,5): [4213613,46397,7963321,4597625,4293975,50000000,50000000,46397,
            49953603,8346863,4772667,3830070,4597155,463905,45448772,54551228,
            45448772,54551228,267835,45180936],
    (3,2,3): [4213613,46397,160725,46397,8346863,50000000,50000000,2386333,
              47613667,8346863,2386333,46397,52339936,47613667,4213613,2386333,
              8427225,50000000,50000000,2432730,47567270],
}

for word, nums in weights.items():
    lam = [R(i,10**8) for i in nums]
    T, c = matrices(word)
    assert len(lam) == len(T) <= 21 and len(c) <= 19
    assert min(lam) >= R(4,10000) and max(lam) < 1
    TT = transpose(T)
    B = matmul(inverse(matmul(TT,T)),TT)
    assert matmul(B,T) == eye(len(c))
    beta = max(sum(map(abs,r)) for r in B)
    # Each contact changes in row one-norm by at most 2*d.
    # Each endpoint potential changes in coefficient one-norm by < 10*d.
    residual = sum(map(abs,add(c,scale(-1,matmul([lam], T)[0]))))
    assert beta < 7 and 1/beta-2*d > R(1,8)
    assert residual < R(1,10**7)
    assert residual + (2*len(lam)+20)*d < R(1,10**6)
    lower = R(4,10000)/8 - R(1,10**6) - 2*len(lam)*R(1,10**8)
    assert lower > R(4,10**5) > len(c)*R(1,10**6)
    print(word, "verified. Rounded norm and residual", float(beta), float(residual))
