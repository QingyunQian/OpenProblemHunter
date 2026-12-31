# PC-91561 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15715) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

In an exploratory check, a candidate extension with a common excited subspace for different flags failed to match the channel. That candidate was discarded. Only the successful test of the orthogonal-sector theorem is included below. The proof uses both balance of a two-by-two coupling and the off-diagonal matrix units. The stability result uses a perturbed isometry.

## Session events

### 01 · 2026-12-31T08:40:48.575Z · github.search_issues

~~~text
{"query":"\"PC-91561\" OR \"PC-091561\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:51:25.496Z · Web search

~~~text
{"type":"search","query":null,"queries":["\"complementary\" \"statistical morphism\" Alimuddin positive trace preserving simulation ensembles channel example positive maps reverse ACIN December","quantum extension positive trace preserving statistical morphism counterexample quantum Blackwell Matsumoto classical input statistical comparison Alberti Uhlmann no positive map"]}
~~~

### 03 · 2026-12-31T08:55:10.505Z · github.search_issues

~~~text
{"query":"\"PC-91561\" OR \"PC-091561\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 04 · 2026-12-31T09:01:53.256Z · Web search

~~~text
{"type":"search","query":"multi-level amplitude damping degradability channel flagged qubit amplitude damping complementary loss jump operator degradable positive trace preserving ensemble simulation Alimuddin Zambrano Acin","queries":null}
~~~

### 05 · 2026-12-31T09:04:15.219Z · github.search_issues

~~~text
{"query":"\"PC-91561\" OR \"PC-091561\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 06 · 2026-12-31T09:08:36.638Z · File input

[91561_verify.py](../trajectory/verify.py)

~~~python
"""Check a noncommuting pair with coherent inputs and a reversible coupling."""
from sympy import Matrix, Rational as F, I, eye, zeros, sqrt, simplify
def equal(m,n):
    assert all(simplify(t)==0 for t in m-n)
def inject(m,i,j):
    o=zeros(6,6)
    o[3*i+1:3*i+3,3*j+1:3*j+3]=m
    return o
# Rational, positive Hermitian square roots for the first loss and the second gain.
# The second pair is a rotation of a diagonal pair using a non-real unitary.
for phase in [I]:
    u=Matrix([[3,4*phase],[-4*phase.conjugate(),3]])/5
    a=[Matrix.diag(F(3,5),F(4,5)),u*Matrix.diag(F(12,13),F(24,25))*u.H]
    b=[Matrix.diag(F(4,5),F(3,5)),u*Matrix.diag(F(5,13),F(7,25))*u.H]
    for i in range(2): equal(a[i].H*a[i]+b[i].H*b[i],eye(2))
    X,Y=[m.H*m for m in a]
    assert X*Y!=Y*X and (2*X-eye(2))[0,0]<0
    W=(X+Y-eye(2)).applyfunc(simplify)
    assert W[0,0]>0 and W.det()>0
    print("swap slack leading minors",W[0,0], W.det())
    basis=[zeros(6,6) for _ in range(3)]
    kraus=[]
    for i in range(2):
        j=1-i
        basis[0][3*i,3*i]=1/sqrt(2)
        for t in range(2):
            basis[t+1][3*i+1:3*i+3,3*i]=a[i][:,t]/sqrt(2)
            basis[t+1][3*i,3*i+1:3*i+3]=b[i][:,t].T/sqrt(2)
        L=b[j]*a[i].inv()
        slack=(eye(2)-L.H*L).applyfunc(simplify)
        K=inject(L,j,i)
        K[3*j,3*i]=1
        kraus.append(K)
        # Equivalent reset using row factors of the slack
        # is evaluated directly below as a trace against this positive matrix.
        equal(a[i].H*slack*a[i],W)
        kraus.append(inject(slack,i,i))
    def channel(rho):
        out=zeros(6,6)
        for i in range(2):
            k,r=kraus[2*i:2*i+2]
            out+=k*rho*k.H
            out[3*i,3*i]+=(r*rho).trace()
        return out
    equal(sum((kraus[2*i].H*kraus[2*i]+kraus[2*i+1] for i in range(2)),zeros(6)),eye(6))
    for i,x in enumerate(basis):
        for j,y in enumerate(basis):
            assert simplify((x*y.H).trace()-int(i==j))==0
            equal(channel(x*y.H),x.T*y.conjugate())
    print("trace preservation and all 9 input matrix units passed")
print("PASS")
~~~

### 07 · 2026-12-31T09:08:42.922Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
swap slack leading minors 677504/2640625 8684928/66015625
trace preservation and all 9 input matrix units passed
PASS
~~~

### 08 · 2026-12-31T09:15:12.658Z · github.search_issues

~~~text
{"query":"\"PC-91561\" OR \"PC-091561\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 09 · 2026-12-31T09:15:42.593Z · Manuscript input

[91561_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A single measurement decides the preorder on a class of complementary pairs
Consider an input space $D=\mathbb C |0\rangle\oplus X$ and two orthogonal sectors on each side, indexed by $i=1,2$. The sectors are $\mathbb C |a_i\rangle\oplus A_i'$ on $A$ and $\mathbb C |e_i\rangle\oplus E_i'$ on $E$, with unit vacuum vectors $a_i,e_i$. Allow arbitrary finite dimensions. Choose $p_i>0$ summing to one, and linear maps $L_i:X\to A_i'$, $R_i:X\to E_i'$ satisfying
~~~

~~~text
## 2. Necessity from the vacuum test
Let $G_j$ be the simulating vacuum effects of the one measurement, and set
~~~

~~~text
## 3. Sufficiency, including coherences
Keep $h_{ij}=c_{ij}/p_i$. For each input sector $j$ define operators $T_{ij}: A_j'\to E_i'$ by
~~~

~~~text
## 4. Stability of this single test
Suppose the two pulled-back vacuum effects are matched in operator norm to within $\delta\ge0$, using one measurement with the three outcomes. This is an error on $D$. If the conditional operators on $B$ are compared in operator norm, one can divide that error by the smallest nonzero eigenvalue of the input density to obtain such a $\delta$ by the Schmidt formula above.
~~~

~~~text
## 5. A noncommuting example
Take $p_1=p_2=1/2$ and all excitation spaces two-dimensional. Put
~~~

### 10 · 2026-12-31T09:15:55.608Z · Remote command

~~~text
python3 pack.py 91561
~~~

Output

~~~text
91561 problems/quantum-information/PC-091561-flagged-vacuum-ensemble-test partial result 2026-12-31T09:15:55Z
~~~

### 11 · 2026-12-31T09:19:22.656Z · github.search_issues

~~~text
{"query":"\"PC-91561\" OR \"PC-091561\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~
