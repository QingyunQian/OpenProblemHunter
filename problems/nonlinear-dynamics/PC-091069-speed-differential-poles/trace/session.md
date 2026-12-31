# PC-91069 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Review of the two indicial projections, the multiplier at zeros of the speed and the separation from the earlier exclusions.

## Session events

### 01 · 2026-12-31T06:21:46.258Z · github.search_issues

~~~text
{"query":"\"PC-91069\" OR \"PC-091069\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:22:57.061Z · Web search

~~~text
{"type":"search","query":"Tufillaro Hookean knot sliding loop balance mean stress oscillatory mode rational meromorphic knot equilibrium continuation loop 2026","queries":null}
~~~

### 03 · 2026-12-31T06:30:47.596Z · Manuscript input

[91069_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Statement and scope
Use the two balance equations of PC-91069. Suppose a regular analytic parametrization of the nonplanar closed curve extends meromorphically to a connected compact Riemann surface containing the parameter circle as a real oval.
~~~

~~~text
## 2. A second product equation and the choice of pole
Write $\gamma=\omega/(2c\nu)$, $\kappa=2+4c^2\nu>2$. Use $Q=\gamma C$ and the transformed variables of [Zhang and Cui, §§3–5](https://github.com/DelicateNorman/sliding-knot-balance/blob/bf88fd3c925c8eb84ffb40a3cb82a9d970feeea0/proof.tex) in [Soga's notation](https://github.com/gawakkyu0603-bit/physics/blob/3eabf655ede72affec1ee559b833ab0c801b6af8/OpenRSI-Physics/physics-commons-pc91069/solution.md). In particular $U+iW=\bar b A$ and $P=|b|^2$ on the real loop. There are real constants $F,N_0$ (vectors), $K,H$ and $a=-F\cdot N_0\ne0$. Define the local differentiation variable by
~~~

~~~text
## 3. Initial comparisons at a pole of $\rho$
Use a local coordinate $z$ at that pole. Write a dot for $z\,d/dz$, and $\deg$ for minus the order at zero, taking the maximum on vectors and $-\infty$ for the zero function. Put
~~~

~~~text
## 4. The vanishing time differential
Put $k=-d>0$. Here differentiation by a prime raises degree by $k$ for any function of nonzero degree. The horizontal position has a pole of degree $m>0$, since otherwise the vertical pole alone would force $d>0$. Put $s=e+k$ as above. We claim
~~~

~~~text
## 5. Two projections force $m=k$
Choose a local primitive $t$ vanishing at the pole. It has a zero of order $k$. Use convergent Puiseux expansions in $t$ on a sector. Set
~~~

~~~text
## 6. A family separating the tests
Use the trefoil of Zhang and Cui §11, with parameter $\theta$, $z=e^{i\theta}$, and small $d_0>0$. Its velocity $v_0$ is specified by
~~~

### 04 · 2026-12-31T06:30:47.669Z · File input

[91069_verify.py](../trajectory/verify.py)

~~~python
"""Exact checks of the new transformed identity and the rational examples."""
from fractions import Fraction as Q
from itertools import product

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

def times(t,x):
    return tuple(t*y for y in x)

def plus(*xs):
    return tuple(map(sum,zip(*xs)))

# Local mode data at real points. Rotate phase to make b positive.
checks = 0
for u,X,Y,b,kappa in product([(1,2,-1), (1,0,0), (2,-3,6)],
                             [(1,2,3), (1,1,-1)],[(0,1,1), (4,-1,2)],
                             [1,2,4],[3,7]):
    rho=dot(u,u)
    if rho==6: continue
    rho={1:1,49:7}[rho]
    P=b*b
    U,W=times(b,X),times(b,Y)
    # A'=-ibu, b'=i(u.A + kappa*rho*b).
    dW=plus(times(-dot(u,Y),Y),times(-dot(u,X)-kappa*rho*b,X),times(-P,u))
    dP=-2*dot(u,W)
    B=dot(U,u)+kappa*rho*P
    assert plus(times(P,dW),times(-dP//2,W))==plus(times(-B,U),times(-P*P,u))
    N=cross(X,Y)
    assert cross(W,N)==times(Q(1,P),plus(times(dot(W,W),U),times(-dot(W,U),W)))
    checks+=1
print("local product and triple-product checks", checks)

# Laurent polynomials in z=exp(i theta) with rational coefficients.
def add(*xs):
    out={}
    for x in xs:
        for n,a in x.items(): out[n]=out.get(n,0)+a
    return {n:a for n,a in out.items() if a}

def mul(x,y):
    return add(*[{a+b:v*w} for a,v in x.items() for b,w in y.items()])

def scale(x,t):
    return {n:t*a for n,a in x.items()}

def deriv(x):  # z*d/dz
    return {n:n*a for n,a in x.items() if n}

for d in [Q(1,10), Q(1,100), Q(1,1000)]:
    r={0:1+2*d*d,3:d,-3:d}
    horiz={2:1,5:2*d,8:d*d,-4:-d*d} # (C1'+i*C2')/i
    vertical={3:d,-3:d,6:d*d,-6:d*d}
    assert add(mul(horiz,{-n:a for n,a in horiz.items()}),mul(vertical,vertical))==mul(r,r)
    y=-1-2*d*d
    assert y*y-4*d*d>0
    assert y+y*y-2*d*d==4*d**4>0
    # For g=r^(-3), compute numerator of
    # product_{j=1}^8 (1 - (z*d/dz)^2/j^2) g over r^19.
    def diff_num(f,n):
        return add(mul(r,deriv(f)),scale(mul(f,deriv(r)),-n))
    n=3
    f={0:Q(1)}
    for j in range(1,9):
        f=add(mul(mul(r,r),f),scale(diff_num(diff_num(f,n),n+1),-Q(1,j*j)))
        n+=2
    assert n==19 and min(f)==-48 and max(f)==48
    # Modulo r, the numerator equals nonzero constant times (Dr)^16.
    # Verify by reducing in Q[z^3,z^-3] / (z^3+z^-3-y/d).
    def reduce_r(q):
        def shift(p):
            a,b=p
            return (-b,a+(y/d)*b)
        def inv(p):
            a,b=p
            return ((y/d)*a+b,-a)
        out=(0,0)
        for m,c in q.items():
            assert m%3==0
            p=(c,0)
            for _ in range(abs(m)//3):
                p=(shift if m>=0 else inv)(p)
            out=plus(out,p)
        return out
    fac={0:Q(1)}
    for j in range(1,9):
        fac=scale(mul(fac,mul(deriv(r),deriv(r))),-Q((2*j+1)*(2*j+2),j*j))
    assert reduce_r(f)==reduce_r(fac)!=(0,0)
    print("d",d,"speed identity OK, six simple roots, h pole",n,
          "position pole",n-1,"squared speed differential pole",2*(n-1))
for q in [Q(m,n) for n in range(2,30) for m in range(1,n)]:
    assert (1+q)*(Q(1,2)+q)-(1-q)*(Q(1,2)-q)==3*q>0
print("two projection indicial difference OK")
~~~

### 05 · 2026-12-31T06:30:54.412Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
local product and triple-product checks 48
d 1/10 speed identity OK, six simple roots, h pole 19 position pole 18 squared speed differential pole 36
d 1/100 speed identity OK, six simple roots, h pole 19 position pole 18 squared speed differential pole 36
d 1/1000 speed identity OK, six simple roots, h pole 19 position pole 18 squared speed differential pole 36
two projection indicial difference OK
~~~

### 06 · 2026-12-31T06:31:14.779Z · Remote command

~~~text
python3 pack.py 91069
~~~

Output

~~~text
91069 problems/nonlinear-dynamics/PC-091069-speed-differential-poles partial result 2026-12-31T06:31:13Z
~~~
