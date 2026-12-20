"""Exact sufficient endpoint test on sparse REAL RATIONAL factors.
Input JSON {"d":3,"k":1,"alpha":"-1/2","pairs":[[{"0":1},{"0":1}]]}.
Each pair is two sparse vectors, with base-d basis index keys. C=sum u v^T.
No dense matrix input, rank heuristic, or floating-point proof verdict.
"""
import json, sys
from fractions import Fraction as F
from collections import defaultdict

def diagnostic(data):
    d,k=data["d"],data["k"]
    if type(d)!=int or d<3 or type(k)!=int or k<1: raise ValueError("dimension")
    if data.get("alpha")!="-1/2": raise ValueError("endpoint only")
    pairs=data["pairs"]
    if type(pairs)!=list or not 1<=len(pairs)<=2:raise ValueError("at most two factors")
    def vector(v):
        if type(v)!=dict: raise ValueError("sparse vector")
        for i,z in v.items():
            if type(z) not in (int,str) or str(int(i))!=i or not 0<=int(i)<d**k:raise ValueError("entry")
            yield tuple((int(i)//(d**l))%d for l in range(k)),F(z)
    C=defaultdict(F)
    for u,v in pairs:
        for i,x in vector(u):
            for j,y in vector(v):C[i,j]+=x*y
    if not any(C.values()):raise ValueError("zero")
    q=F(0)
    for mask in range(1<<k):
        tr=defaultdict(F)
        for (i,j),z in C.items():
            if all(a==b for l,(a,b) in enumerate(zip(i,j)) if mask>>l&1):
                tr[tuple((a,b) for l,(a,b) in enumerate(zip(i,j)) if not mask>>l&1)]+=z
        q+=F(-1,2)**mask.bit_count()*sum(t*t for t in tr.values())
    return q

if __name__=="__main__":
    if len(sys.argv)>1:
        with open(sys.argv[-1]) as fd:q=diagnostic(json.load(fd))
        print("exact q",q,"strict negative witness" if q<0 else "no refutation")
    else:
        test=dict(d=3,k=4,alpha="-1/2",pairs=[[{str(i*27):"1/68719476736"},{str(i*27):1}] for i in range(3)])
        for case in [test,dict(test,d=2),dict(test,k=0),dict(test,alpha="-.499")]:
            try:diagnostic(case)
            except ValueError:pass
            else:raise AssertionError()
        assert diagnostic(dict(test,pairs=test["pairs"][:2]))==0
        print("Tiny rank-three input rejected, two-term saturation exact")
        print("Tomar reported sufficient upper endpoints for t=-alpha")
        print("k=4 t<=79/160 (d=3: 4979/10000), k=5 t<=9/20 (d=3: 47/100), k>=6 t<=11/(5k)")
