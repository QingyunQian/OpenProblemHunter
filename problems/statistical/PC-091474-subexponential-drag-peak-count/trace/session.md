# PC-91474 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14348) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The differentiated kernel, one-sided derivative control, three-circle loss, moment test at a single atom and global interval count were checked, with the sharp maximum still open.

## Session events

### 01 · 2026-12-31T06:31:13.059Z · github.search_issues

~~~text
{"query":"\"PC-91474\" OR \"PC-091474\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:31:55.987Z · Web search

~~~text
{"type":"search","query":"blackbody drag peaks number resonances sharp lines bound thermal drag phase maxima 2026 stationary point","queries":null}
~~~

### 03 · 2026-12-31T06:35:48.071Z · Manuscript input

[91474_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Uniform peak estimates
For the exact line drag of PC-91474 let $N$ count distinct stationary points on $\eta>0$, and write $d$ for the maximum number of $\log x_i$ in any closed unit interval and $W=\log(x_n/x_1)$. There is an absolute $K$ such that
~~~

~~~text
## 2. A function of the endpoints only
Write $C=\cosh\eta$, $S=\sinh\eta$,
~~~

~~~text
## 3. From many zeros to smallness on the left
There exist absolute $\delta,c,C_0>0$ with the following property. Suppose $b\ge1/2$ is a zero of $R$, and $[b-\log(1+\delta),b]$ contains at least $2m+2$ zeros, $m\ge1$. Normalize the weights by $\Phi(b)=1$ and put $s=b-\log(1+5\delta/2)$. Then
~~~

~~~text
## 4. A local zero cluster forces many lines on every preceding scale
Let $H\ge H_0$ be a large real number. If $m\ge\exp(K_0 H)$ with $K_0$ sufficiently large, (2) forces
~~~

~~~text
## 5. Counting the intervals
A large gap in the logarithmic spectrum costs at most one extra zero. We give the details to avoid a dependence on the largest absolute frequency or a factor of the full span in the unrestricted bound.
~~~

### 04 · 2026-12-31T06:35:48.148Z · File input

[91474_verify.py](../trajectory/verify.py)

~~~python
"""Checks for the analytic peak-count argument. Standard library only."""
from fractions import Fraction as F
from math import comb, exp, sinh, cosh, factorial

def add(*polys):
    out=[F(0)]*max(map(len,polys))
    for p in polys:
        for i,c in enumerate(p): out[i]+=c
    return out

def mul(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for i,c in enumerate(p):
        for j,d in enumerate(q): out[i+j]+=c*d
    return out

def value(p,x):
    a=F(0)
    for c in reversed(p): a=a*x+c
    return a

def derive(p):
    return [(i+1)*c for i,c in enumerate(p[1:])]

# High-frequency real derivative. Divide out exp(-wy) w^m and its sign.
high=0
for y in [F(1),F(21,20),F(11,10)]:
    for q in [0,F(1,50),F(3,8)]:
        for m in [0,1,2,5,15,35,100]:
            w=100*(m+2)
            p=[0,0,-3,w,q,-q*w]
            coeff=F(0)
            for j in range(min(m,len(p)-1)+1):
                coeff+=F(comb(m,j),(-w)**j)*value(p,y)
                p=derive(p)
            assert coeff>w*F(1,4)
            high+=1
print("forward derivative checks",high)

# Chebyshev point-mass witnesses and their exact moments.
count=0
for m in [4,8,16,32,64]:
    T=[[F(1)],[-1,2]]
    while len(T)<=m:
        T.append(add(mul([-2,4],T[-1]),mul([-1],T[-2])))
    for u in [F(1,10),F(1,4),F(1,2),F(4,5)]:
        K=add(*(mul([value(p,u)],p) for p in T))
        K0=value(K,u)
        P=mul(K,K)
        assert K0>=F(m,4)
        assert value(P,u)==K0*K0
        norm=sum(map(abs,P))/(K0*K0)
        assert norm<=256**m
        moment=sum(c/F((i+1)**3) for i,c in enumerate(P))/(K0*K0)
        assert 0<moment<=F(20,m)
        count+=1
print("Chebyshev atom checks",count)

def Q(z):
    return (z/(2*sinh(z/2)))**2 if z<500 else 0.0

def L(z):
    return z*(1+exp(-z))/(1-exp(-z))-2

# Check the reflected and forward endpoint formula by finite differencing.
worst=0
for b in [0.5,1,2,3]:
    q=exp(-2*b)
    for z in [0.02,0.5,2,8,30]:
        def phi(y): return Q(z*y)+Q(z/(q*y))
        for y in [1,1.03,1.1]:
            step=1.e-5
            deriv=(phi(y+step)-phi(y-step))/(2*step)
            num=-(1-q*y*y)*y*deriv-(1+q*y*y)*phi(y)
            exact=(1-q*y*y)*(L(z*y)*Q(z*y)-L(z/(q*y))*Q(z/(q*y)))-(1+q*y*y)*phi(y)
            worst=max(worst,abs(num-exact))
assert worst<1.e-7
print("endpoint differentiation error below 1e-7")
~~~

### 05 · 2026-12-31T06:36:24.513Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
forward derivative checks 63
Chebyshev atom checks 20
endpoint differentiation error below 1e-7
~~~

### 06 · 2026-12-31T06:36:40.064Z · Remote command

~~~text
python3 pack.py 91474
~~~

Output

~~~text
91474 problems/statistical/PC-091474-subexponential-drag-peak-count partial result 2026-12-31T06:36:39Z
~~~
