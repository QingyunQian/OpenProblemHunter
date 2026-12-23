def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
for h in range(1,8):
    for bonds in product((-1,1),repeat=h):
        for spin in product((-1,1),repeat=h+1):
            terms=[j*x*y for j,x,y in zip(bonds,spin,spin[1:])]
            for i,t in enumerate(terms):
                if t<0:
                    z=tuple(-x if k<=i else x for k,x in enumerate(spin))
                    check(sum(j*x*y for j,x,y in zip(bonds,z,z[1:]))-sum(terms)==2)
print("All signed paths and spins through length seven, every prefix gain checked")
