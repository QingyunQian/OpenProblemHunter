# SPDX-License-Identifier: Apache-2.0
from cmath import exp,pi
from math import sqrt,log
D=3
X=[[int(i==j) for j in range(D)] for i in range(D)]
Z=[[exp(2j*pi*i*j/D)/sqrt(D) for j in range(D)] for i in range(D)]
def overlap(a,b):
    return abs(sum(x.conjugate()*y for x,y in zip(a,b)))**2
assert all(abs(overlap(a,b)-1/D)<1e-12 for a in X for b in Z)
v,loss=.97,.02
S=0
for basis in (X,Z):
    for i,w in enumerate(basis):
        probs=[(1-loss)*(v*overlap(w,u)+(1-v)/D) for u in basis]
        assert abs(sum(probs)+loss-1)<1e-12
        S+=probs[i]/(2*D)
for d in (1,2):
    bound=(1+sqrt(d/D))/2
    sys=.004+.004+.002
    cutoff=bound+sys+sqrt(log(1000)/20000)
    print('memory',d,'bound',round(bound,7),'visibility at zero loss',round((3*bound-1)/2,7))
    print('cutoff',round(cutoff,7),'expected',round(S,7),'worst mean',round(S-sys,7))
    assert S-sys>cutoff and cutoff<.937
import numpy as np
import cvxpy as cp
from itertools import product
I=np.eye(2)
axes=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
p=np.array([1,0,0,1])
Omega=np.outer(p,p)
v=.90
def test(refs,r):
    delta=sqrt(2-2*sqrt((1+r)/2))
    masses=cp.Variable(len(refs),nonneg=True)
    cost=cp.Variable()
    cons=[cp.sum(masses)==2]
    for x in [0,2]:
        errs=[]
        for a in range(2):
            P=(I+(-1)**a*axes[x])/2
            J=v*Omega/2+(1-v)*np.kron(P.T,P)
            vals=[cp.Variable((2,2),hermitian=True) for _ in refs]
            for H in vals:cons.append(H>>0)
            M=sum(cp.kron(B,H) for B,H in zip(refs,vals))
            pos,neg=(cp.Variable((4,4),hermitian=True) for _ in range(2))
            cons.extend([J-M==pos-neg,pos>>0,neg>>0])
            errs.append(cp.real(cp.trace(pos+neg)))
            if a==0:prev=vals
            else:
                for b in range(len(refs)):
                    cons.append(cp.trace(vals[b]+prev[b])==masses[b])
        cons.append(sum(errs)<=cost)
    prob=cp.Problem(cp.Minimize(cost),cons)
    opt=prob.solve(solver='SCS',eps=1.e-7,max_iters=100000,verbose=False)
    residual=max(float(np.max(abs(np.asarray(c.violation())))) for c in cons)
    assert prob.status=='optimal' and abs(opt-2*v)<2.e-5 and residual<2.e-5
    print(len(refs),'supports, delta %.7f, allowed %.7f, SDP %.5f'%(delta,4*delta,opt),
          'constraint residual < 2e-5','excluded' if opt>4*delta else 'inside outer set')
refs=[(I+t*P)/2 for P in axes for t in (-1,1)]
test(refs,1/sqrt(3))
refs.extend((I+sum(t*P for t,P in zip(signs,axes))/sqrt(3))/2
            for signs in product((-1,1),repeat=3))
test(refs,1/sqrt(2))
