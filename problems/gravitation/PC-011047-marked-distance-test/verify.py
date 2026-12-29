"""Exact checks of the boundary symbol and elementary chord estimate."""
from fractions import Fraction as F

def rank(m):
    rows = [list(map(F, r)) for r in m]
    k = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(k,len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[k],rows[pivot]=rows[pivot],rows[k]
        a = rows[k][j]
        rows[k] = [x/a for x in rows[k]]
        for i in range(k+1,len(rows)):
            z = rows[i][j]
            rows[i] = [x-z*y for x,y in zip(rows[i],rows[k])]
        k += 1
    return k

checks = 0
for i in range(1,31):
    for j in range(1,i+1):
        # Tangential symbol xi=(x,y) with positive norm k.
        x,y,k = i*i-j*j, 2*i*j, i*i+j*j
        # Variables h00, h01/i, h02/i, h11, h12, h22, w.
        matrix = [
            [0,0,0,1,0,0,-2], [0,0,0,0,1,0,0], [0,0,0,0,0,1,-2],
            [-x,-2*k,0,x,2*y,-x,0], [-y,0,-2*k,-y,2*x,y,0],
            [-k,-2*x,-2*y,k,0,k,0], [0,2*x,2*y,-k,0,-k,4*k]]
        assert rank(matrix)==7
        # Sphere chord through (1,0) and the rational point (c,s).
        c,s = F(x,k), F(y,k)
        assert c*c+s*s == 1
        chord2 = (1-c)**2+s*s
        radial2 = ((1+c)/2)**2+(s/2)**2
        assert radial2 == 1-chord2/4
        checks += 1
print("PASS: full rank of the decaying boundary symbol and chord identity", checks)
