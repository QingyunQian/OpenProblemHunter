"""Exact matrix-unit check of the single-use protocol for PC-2114.

Write r=sqrt(2)-1 and u=sqrt(2r), both positive. Each scalar is an integer
polynomial in u, with r represented separately. Reduce by u^2=2r and
r^2=1-2r. Vector amplitudes omit the common factor 1/sqrt(D).
"""
from itertools import product

def require(test):
    if not test:
        raise AssertionError("single-use audit failed")

# Coefficients on 1, r, u, ru, in that order.
ONE, R, U = (1,0,0,0), (0,1,0,0), (0,0,1,0)
ZERO = (0,0,0,0)

def add(*args):
    return tuple(map(sum, zip(ZERO, *args)))

def neg(a):
    return tuple(-v for v in a)

def times_r(a):
    w,x,y,z = a
    return x,w-2*x,z,y-2*z

def times_u(a):
    w,x,y,z = a
    return 2*z,2*y-4*z,w,x

def mul(a,b):
    return add(*(tuple(c*v for v in t) for c,t in
                 zip(a, (b, times_r(b), times_u(b), times_r(times_u(b))))))

def dot(x,y):
    return add(*(mul(a,b) for a,b in zip(x,y)))

D = (2,2,0,0)
P = (1,-1,0,0)  # p = 2-sqrt(2)
BITS = (0,1)
Q = tuple(product(BITS, BITS, range(3)))  # X,R,M with M=0,1,2 for x,y,z

def ket(i):
    # X,R,M order. M is sent to Bob. The input i remains at Alice.
    v = dict.fromkeys(Q, ZERO)
    v[0,0,i] = U
    v[1,0,2] = U
    v[1,1,i] = R if not i else neg(R)
    v[1,1,1-i] = ONE if not i else neg(ONE)
    return v

def undo(i, bad=False):
    v = ket(i)
    if i:
        # XR rotation mapping the second branch to the first.
        for j in range(3):
            a,c = v[0,0,j], v[1,1,j]
            v[0,0,j] = neg(add(times_r(a),times_u(c)))
            v[1,1,j] = add(times_u(a), neg(times_r(c)))
        if bad:
            v[1,0,2] = neg(v[1,0,2])
    return tuple(v[s] for s in Q)

def row(i,x):
    v = ket(i)
    return tuple(v[x,r,j] for r,j in product(BITS, range(3)))

def check_encoder_and_readout():
    require(add(ONE,times_r(R)) == mul(D,R))
    require(add(times_u(U),times_u(U)) == mul(D,P))
    require(add(times_r(R),times_u(U)) == ONE)
    require(add(P,R) == ONE)
    # The R=0 and R=1 columns before normalization are orthogonal,
    # with squared norms D*p and D*r independently of the input i.
    for i in BITS:
        cols = [[ket(i)[x,r,j] for x,j in product(BITS,range(3))] for r in BITS]
        require(dot(*cols) == ZERO)
        for r,prob in enumerate((P,R)):
            require(dot(cols[r],cols[r]) == mul(D,prob))
        # Bob's conditional RM states have orthogonal supports.
        require(dot(row(i,0),row(i,1)) == ZERO)
        require(dot(row(i,0),row(i,0)) == times_u(U))
        require(dot(row(i,1),row(i,1)) == add(ONE,ONE))
    for x,y in product(BITS,repeat=2):
        require(dot(row(0,x),row(1,y)) == ZERO)
    require(undo(0) == undo(1))

def actual(i,j,b,c,bad=False):
    # Unnormalized result for |i,b><j,c|. Unused outputs are 0.
    if b != c:
        return {}  # Bob's input is measured
    if b == 0:
        return {(i,0,j,0):dot(undo(i,bad),undo(j,bad))}
    if i != j:
        return {}  # Alice discards the input
    # The projective readout of RM is deterministic by the support check.
    return {(0,i,0,i):add(*(dot(row(i,x),row(i,x)) for x in BITS))}

def target(i,j,b,c):
    if b != c or (b and i != j):
        return {}
    return {((1-b)*i,b*i,(1-b)*j,b*j):D}

def main():
    check_encoder_and_readout()
    errors = 0
    for args in product(BITS,repeat=4):
        require(actual(*args) == target(*args))
        errors += int(actual(*args,bad=True) != target(*args))
    require(errors == 2)
    print("One-use encoder, Schmidt weights, orthogonal supports and correction passed.")
    print("Matrix units verified: 16")
    print("Mismatches after a wrong sign in the identity branch:",errors)

if __name__ == "__main__":
    main()
