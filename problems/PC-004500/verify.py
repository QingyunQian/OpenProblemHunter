"""Exact integer contraction and Gram bounds. Python 3, NumPy, SymPy."""
from itertools import permutations,product
from math import isqrt
import json
from pathlib import Path
import numpy as np
import sympy as sp
S=list(permutations(range(3)))
def key(p):
    # Relabel the three copies independently on the two sides.
    return min(tuple(k[s[j]]+3*i for j in h for i,s in enumerate(p))
               for k in S for h in S)
keys=[key(p) for p in product(S,repeat=4)]
def contract(U,k):
    a,b=U
    W=[(a,b,[3*j+i for j in range(4)]) for i in range(3)]
    W.extend((a,-b,list(k[i:i+4])) for i in [0,4,8])
    while len(W)>1:
        _,i,j=max((20*len(set(x)&set(y))-len(x)-len(y),i,j)
                  for i,(_,_,x) in enumerate(W)
                  for j,(_,_,y) in enumerate(W) if i>j)
        A,B,x=W.pop(i)
        C,D,y=W.pop(j)
        z=sorted(set(x)&set(y))
        def mul(a,b):
            return np.tensordot(a,b,axes=([x.index(q) for q in z],[y.index(q) for q in z]))
        H=mul(A,C)
        J=mul(B,D)
        W.append((np.asarray(H-J,dtype=object),np.asarray(mul(A+B,C+D)-H-J,dtype=object),[q for q in x+y if q not in z]))
    a,b,x=W.pop()
    return int(a),int(b)
def overlap(s,t,d):
    return d**([1,2,1,3][sum(i==j for i,j in zip(s,t))])
def check(v):
    d,rn,rd,L,A,B=v
    A=np.array(A,dtype=object)
    B=np.array(B,dtype=object)
    if A.shape!=(d*d,d*d) or B.shape!=A.shape:raise ValueError("gate shape")
    for x in (A,B):
        if any(type(i)!=int for i in x.flat):raise ValueError("integer")
    a=A.T@A+B.T@B-L**2*np.eye(d*d,dtype=object)
    b=A.T@B-B.T@A
    err=isqrt(int(np.sum(a*a+b*b)))+1
    if 100000000*err>=L**2:raise ValueError("polar factor")
    U=[x.reshape((d,)*4) for x in (A,B)]
    tensor={k:contract(U,k) for k in sorted(set(keys))}
    G0=sp.Matrix([[overlap(s,t,d) for s in S] for t in S])
    G=sp.kronecker_product(G0,G0)
    W=G[:,::7]
    P=W*W[::7,:].inv()*W.T
    r=sp.Rational(rn,rd)
    target=P-r*(G-P)
    D=0
    for k,value in zip(keys,target):
        x,y=tensor[k]
        D+=(sp.Rational(x,L**6)-value)**2+sp.Rational(y,L**6)**2
    bound2=D/(d*(d-1)*(d-2))**4
    if bound2>=(r/3)**2 or 7*sp.Rational(err,L**2)>=r/6:
        raise ValueError((d,float(bound2)**.5))
    print("d",d,"r",r,"Gram bound %.3g polar bound %.3g"%(float(bound2)**.5,7*err/L**2))
for v in json.loads(Path(__file__).with_name("gates.json").read_text()):
    check(v)
