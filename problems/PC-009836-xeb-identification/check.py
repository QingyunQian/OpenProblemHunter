"""Independent checks of the two indistinguishable Pauli models in proof.md."""
from fractions import Fraction as F
from itertools import permutations, product

axes = range(3)
def cliffords():
    for perm in permutations(axes):
        parity = (-1)**sum(perm[i]>perm[j] for i in axes for j in range(i+1,3))
        for signs in product((1,-1),repeat=3):
            if parity*signs[0]*signs[1]*signs[2]==1:
                yield perm, signs


def probs(ev):
    x,y,z = ev
    return [(1+x+y+z)/4, (1+x-y-z)/4, (1-x+y-z)/4, (1-x-y+z)/4]


def check(g,b):
    s = 1-b/4
    w = [s,F(1),F(1)]
    eye = (tuple(axes),(1,1,1))
    T = [[[F(0)]*3 for _ in axes] for _ in range(3)]
    errs = [F(0),F(0)]
    budgets = [F(0),F(0)]
    group = list(cliffords())
    assert len(group)==24
    for perm,signs in group:
        idle = (1-g) if (perm,signs)==eye else 0
        mass = g/24+idle
        depol = (g*(1-b)/24+idle)/mass
        for model in (0,1,2):
            ev = [F(1)]*3
            for i,j in enumerate(perm):
                if model:
                    ev[j] = depol*(w[j]/w[i] if model==2 else 1)
                # On the diagonal paired Pauli subspace, the two signs cancel.
                T[model][j][i] += mass*ev[j]*signs[i]**2
            p=probs(ev)
            assert min(p)>=0 and sum(p)==1
            if model:
                errs[model-1]+=mass*2*(1-p[0])/3
                budgets[model-1]+=mass*max(abs(x-1) for x in ev)
    assert max(budgets)<=2*g*b
    assert errs[0]==g*b/2
    assert errs[0]-errs[1]==g*(1-b)*(s+1/s-2)/9
    assert errs[0]-errs[1]>=(2*g*b)**2/(1152*g)
    states = [[F(0),F(0),F(1)] for _ in T]
    for m in range(41):
        ideal,x,y = (v[2] for v in states)
        assert ideal==(1+2*(1-g)**m)/3
        assert x==y==((1-g*b)**m+2*(1-g)**m)/3
        for k,t in enumerate(T):
            states[k]=[sum(row[i]*states[k][i] for i in axes) for row in t]
    print("gap",g,"beta",b,"infidelities",*errs,"separation",errs[0]-errs[1])


if __name__=="__main__":
    for gap,beta in product([F(1),F(1,4),F(1,17)],[F(1,32),F(1,512)]):
        check(gap,beta)
    print("24 Cliffords, 6 parameter choices, depths 0 through 40 passed.")
