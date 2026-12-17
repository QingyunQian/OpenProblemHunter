"""Optional witness discovery. The independent check.py needs no external packages."""
from itertools import combinations
from math import lcm
from fractions import Fraction
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from check import parents, data, forbidden, grid, sym, wt

def build(S,R,L,plus,comm,extra):
    d = 256
    I = np.eye(d,dtype=int)
    B = np.array([[3 if comm(i,j) else -3 for j in range(d)] for i in range(d)])
    t = next(x for x in range(16384) if all(sym(x,s)==wt(s)%2 for s in S))
    shadow = B * np.array([(-1)**(wt(x)+sym(x,t)) for x in R])
    E = {"n":16*I[0]-B[0]}
    E.update({f"l{i}":B[i]-16*I[i] for i in sorted((L-{0})|set(extra))})
    for a,b in combinations(sorted(L-{0}),2):
        c = plus(a,b)
        if c<=b or c not in L or not comm(a,b):
            continue
        h = [0,a,b,c]
        for g in range(1,d):
            if min(B[g,h])<0:
                continue
            gh = [plus(g,i) for i in h]
            if min(gh)==g:
                E[f"t{a},{b},{g}"] = 3*(B[gh]-48*I[gh]).sum(axis=0)-32*I[h].sum(axis=0)
    U = {f"b{i}":B[i]-16*I[i] for i in range(1,d) if i not in L}
    U.update({f"s{i}":shadow[i] for i in range(d)})
    return E,U,I

def discover(E,U,I):
    basic = {k:v for k,v in E.items() if k[0]!='t'}
    for eq,ineq in [(basic,U),(E,{}),(E,U)]:
        A = np.array(list(eq.values())+list(ineq.values()))
        out = linprog(np.zeros(len(A)),A_ub=A.T,b_ub=-I[0],
                      bounds=[(None,None)]*len(eq)+[(0,None)]*len(ineq))
        if not out.success:
            continue
        nz = np.where(abs(out.x)>1e-9)[0]
        for limit in (1000,100000,100000000):
            fs = [Fraction(x).limit_denominator(limit) for x in out.x[nz]]
            d = lcm(*(x.denominator for x in fs))
            if d>10**13:
                continue
            q = [int(x*d) for x in fs]
            r = np.array(q,dtype=object)@A[nz]
            if max(r)<=0 and r[0]<0:
                break
        else:
            nz = np.arange(len(A))
            # Use the normalization row to absorb small positive residuals.
            q = np.array([round(10**6*x) for x in out.x],dtype=object)
            r = q@A
            q[0] += max(0,(int(max(r[1:]))+2)//3)
            r = q@A
        assert max(r)<=0 and r[0]<0
        return {(list(eq)+list(ineq))[i]:int(a) for i,a in zip(nz,q) if a}
    raise ValueError("No witness obtained")

if __name__=="__main__":
    rows = {}
    for i,S in enumerate(parents()):
        R,L,plus,comm = data(S)
        if forbidden(L,plus,comm):
            continue
        cases = grid(L,plus,comm) if i==55 else [[]]
        for j,extra in enumerate(cases):
            tag = str(i)+(f"-{j}" if extra else "")
            rows[tag] = discover(*build(S,R,L,plus,comm,extra))
    Path("rediscovered.json").write_text(json.dumps(rows))
    print(len(rows),"witnesses written to rediscovered.json")
