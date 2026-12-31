"""Small exact examples of the finite and Laurent reductions."""
from itertools import product, combinations


def forms():
    group = list(product(range(4), repeat=2))

    def Q(form, x):
        a,b,c = form
        i,j = x
        return (a*i*i + 2*b*i*j + c*j*j) % 8

    def B(form, x, y):
        a,b,c = form
        i,j = x
        l,m = y
        return (a*i*l + b*(i*m+j*l) + c*j*m) % 4

    bases = [(x,y) for x,y in product(group,repeat=2)
             if (x[0]*y[1]-x[1]*y[0]) % 2]
    unseen = {(a,b,c) for a,b,c in product(range(8),range(4),range(8))
              if (a*c-b*b) % 2}
    while unseen:
        f = min(unseen)
        orbit = {(Q(f,x),B(f,x,y),Q(f,y)) for x,y in bases}
        assert orbit <= unseen
        unseen -= orbit
        zeroes = [x for x in group if not Q(f,x)]
        lagrangian = next((H for H in combinations(zeroes,4)
                           if all(((x+y)%4,(z+w)%4) in H
                                  for (x,z),(y,w) in product(H,repeat=2))), None)
        print("Representative",f,"orbit",len(orbit),"Lagrangian",lagrangian)


def laurent():
    # Every scalar unit of range at most two with odd constant and even tails
    # gives a change of basis whose norm is a Laurent Gram matrix.
    def mul(f,g):
        h = {}
        for j,x in f.items():
            for k,y in g.items():
                h[j+k] = h.get(j+k,0)+x*y
        return {i:c%8 for i,c in h.items() if c%8}

    def norm(f):
        return mul(f,{-j:x for j,x in f.items()})

    count = 0
    for a,b,c,d,e in product(range(0,8,2),range(0,8,2),range(1,8,2),
                             range(0,8,2),range(0,8,2)):
        gram = norm(dict(enumerate((a,b,c,d,e),-2)))
        for scale in (2,4):
            assert all(x%scale == 0 for j,x in gram.items() if j)
            U = {j:-x for j,x in gram.items() if j>0 and x//scale % 2}
            U[0] = 1
            gram = mul(norm(U),gram)
        assert set(gram) == {0} and gram[0]%2
        count += 1
    print("Z/8 Laurent reduction examples",count)


if __name__ == "__main__":
    forms()
    laurent()
    print("PASS")
