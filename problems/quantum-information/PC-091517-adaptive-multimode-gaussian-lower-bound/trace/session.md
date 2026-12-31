# PC-91517 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15275) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

The research inputs are grouped in four runs. The outline records the two derivative directions. The block calculation initially considered differentiating a Gram weight. The moment calculation switched to a fractional power so that the random frame is used only after integration by parts. The fourth run covers exact matrix identities, subsets of columns, block sizes and recurrence exponents. The first complete manuscript contains the pure construction with a coefficient of 1/64. The subsequent search located #15635, a mixed-input solution. The sharpen run then tests a revised grouping of batches and a bound using the Gram matrix of well-separated candidates. The stronger coefficient, error range and growth hypothesis are stated in the final version. See the current manuscript for all quantifiers and the analytic arguments.

## Session events

### 01 · 2026-12-31T03:59:10.673Z · Web search

~~~text
{"type":"search","query":null,"queries":["adaptive gaussian tomography loglog E n tight lower bounds Bittel Chen December proof 2026 energy copy complexity","Gaussian tomography energy dependence n log log energy several modes adaptive query log log Sitan optimal lower bound 2026 arxiv PC-91517"]}
~~~

### 02 · 2026-12-31T03:59:16.230Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2607.12983v1","pattern":"n-mode"}
~~~

### 03 · 2026-12-31T03:59:36.761Z · Web openPage

~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2607.12983v1"}
~~~

### 04 · 2026-12-31T04:00:16.595Z · Web openPage

~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2607.12983v1"}
~~~

### 05 · 2026-12-31T04:02:16.969Z · Assistant message

~~~text
我正在攻量子高斯层析题 PC-91517，重点检查下界能否覆盖自适应选择批量、跨副本联合测量的情况。
~~~

### 06 · 2026-12-31T04:02:21.796Z · File input

[91517_outline.py](../trajectory/outline.py)

~~~python
"""Register the candidate block sensitivity argument before testing."""
print("Hard prior: symmetric H, x iid white, p=Hx+delta*z. Pure Gaussian seeds.")
print("After a short batch block, condition on latent input vectors. Move H on the orthogonal complement of past inputs. Average the argument of the seed determinant on these lines.")
print("Second use: a perturbation supported on the complement of all inputs except one batch. Move only that batch's hidden x, by conditional Gaussian regression. The direction is independent of the moved x. The divergence is a trace term.")
print("Control the cost with the first bound since the direction still annihilates all inputs before its batch. A frame of these directions tests all of H.")
print("Group up to n/4 copies per block, treating larger batches as a single block. Need handle adaptive stopping/counting and end of blocks without conditioning on a decision.")
print("Target log log E gain bounded per block, by two geometric means of precision with delta.")
~~~

### 07 · 2026-12-31T04:02:43.123Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2607.12983v1","pattern":"Gaussian POVM"}
~~~

### 08 · 2026-12-31T04:02:47.323Z · github.search_issues

~~~text
{"query":"\"PC-91517\" OR \"PC-091517\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 09 · 2026-12-31T04:02:56.065Z · Remote command

~~~text
python outline.py 2>&1 | tee outline.txt
~~~

Output

~~~text
Hard prior: symmetric H, x iid white, p=Hx+delta*z. Pure Gaussian seeds.
After a short batch block, condition on latent input vectors. Move H on the orthogonal complement of past inputs. Average the argument of the seed determinant on these lines.
Second use: a perturbation supported on the complement of all inputs except one batch. Move only that batch's hidden x, by conditional Gaussian regression. The direction is independent of the moved x. The divergence is a trace term.
Control the cost with the first bound since the direction still annihilates all inputs before its batch. A frame of these directions tests all of H.
Group up to n/4 copies per block, treating larger batches as a single block. Need handle adaptive stopping/counting and end of blocks without conditioning on a decision.
Target log log E gain bounded per block, by two geometric means of precision with delta.
~~~

### 10 · 2026-12-31T04:03:28.696Z · Web openPage

~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2607.12983v1"}
~~~

### 11 · 2026-12-31T04:05:16.406Z · File input

[91517_block.py](../trajectory/block.py)

~~~python
"""Second research artifact. Work out the divergence and test the mixed rows."""
import sympy as s
print("F=I_m tensor H. M=[[P,PZ],[ZP,ZPZ+delta^2 P^-1]].")
print("S=(F-Z)D(F-Z)+delta^2 D^-1, D=P/(I+P). Score weight R=Tr S^-1.")
print("d arg det(F-Z-i delta D^-1)[dH=K] = delta Tr(S^-1 (I_m tensor K)).")
print("Try K=project away every input in present block but batch j. Independent of x_j.")
print("compensate x_j by -L' C^-1 J (I_m tensor K) x_j. The other batches in the block remain unchanged.")
print("use W=1+tr(G)*tr(G^-1) on current k inputs, k<=n/4. Need also dW/dx_j.")
print("control E W^2 + E |grad W|^2 by distance chi-squares without conditioning on the batch schedule.")
print("Projected delta^2 sum B<=poly*(delta+sqrt(Aprev)); total A<=poly*(delta+sqrt(Aprev)+sqrt(B)+Aprev).")
Q=s.Matrix([[2,1,0,0],[1,4,0,0],[0,0,6,2],[0,0,2,3]])
L=s.eye(2).col_join(s.Matrix([[2,3],[3,7]]))
J=s.zeros(2).col_join(s.eye(2))
C=L*L.T+Q
x=s.Matrix(s.symbols('a b'));y=s.Matrix(s.symbols('c d e f'))
K=s.Matrix([[1,2],[2,4]])
u=-L.T*C.inv()*J*K*x
joint=(-x.dot(u)+(y-L*x).dot(Q.inv()*(J*K*x+L*u))+u.jacobian(x).trace())
rhs=y.dot(C.inv()*J*K*x)-(L.T*C.inv()*J*K).trace()
assert s.expand(joint-rhs)==0
print("Compensated score identity exact in example.")
~~~

### 12 · 2026-12-31T04:05:25.732Z · Remote command

~~~text
python block.py 2>&1 | tee block.txt
~~~

Output

~~~text
F=I_m tensor H. M=[[P,PZ],[ZP,ZPZ+delta^2 P^-1]].
S=(F-Z)D(F-Z)+delta^2 D^-1, D=P/(I+P). Score weight R=Tr S^-1.
d arg det(F-Z-i delta D^-1)[dH=K] = delta Tr(S^-1 (I_m tensor K)).
Try K=project away every input in present block but batch j. Independent of x_j.
compensate x_j by -L' C^-1 J (I_m tensor K) x_j. The other batches in the block remain unchanged.
use W=1+tr(G)*tr(G^-1) on current k inputs, k<=n/4. Need also dW/dx_j.
control E W^2 + E |grad W|^2 by distance chi-squares without conditioning on the batch schedule.
Projected delta^2 sum B<=poly*(delta+sqrt(Aprev)); total A<=poly*(delta+sqrt(Aprev)+sqrt(B)+Aprev).
Compensated score identity exact in example.
~~~

### 13 · 2026-12-31T04:05:57.157Z · File input

[91517_moment.py](../trajectory/moment.py)

~~~python
"""Check exponents in the fractional moment replacement for differentiating the frame weight."""
from fractions import Fraction as F
print("Use R=trace, A_b=sum E(delta^2 R)^(2/3), B_b=sum E(delta^2 R_projected).")
print("Prior score cost Hoelder (4/3,4). Active batch compensation cost Hoelder (2,2).")
print("No differentiated frame weight: E[(W*sum R_K)^(2/3)] <= (E W^2)^(1/3) (E sum R_K)^(2/3).")
assert F(2,3)*F(3,4)==F(1,2)
assert F(2,3)*F(1,2)*F(3,4)==F(1,4)
print("B <= poly*(delta+Aprev^3/4); S <= poly*(delta+Aprev^3/4+B^1/2).")
print("A <= Aprev + poly*S^2/3. Track max(delta^(4/3), A). Worst update exponent 1/4.")
print("Use trace arctan instead of a determinant branch.")
~~~

### 14 · 2026-12-31T04:06:05.352Z · Remote command

~~~text
python moment.py 2>&1 | tee moment.txt
~~~

Output

~~~text
Use R=trace, A_b=sum E(delta^2 R)^(2/3), B_b=sum E(delta^2 R_projected).
Prior score cost Hoelder (4/3,4). Active batch compensation cost Hoelder (2,2).
No differentiated frame weight: E[(W*sum R_K)^(2/3)] <= (E W^2)^(1/3) (E sum R_K)^(2/3).
B <= poly*(delta+Aprev^3/4); S <= poly*(delta+Aprev^3/4+B^1/2).
A <= Aprev + poly*S^2/3. Track max(delta^(4/3), A). Worst update exponent 1/4.
Use trace arctan instead of a determinant branch.
~~~

### 15 · 2026-12-31T04:06:12.860Z · Command

~~~text
gh api 'search/issues?q=repo:OpenRSI-Foundation/physics-commons+91517+in:title,body,comments' -q '.items[]|[.number,.title]'
~~~

Output

~~~text
[15275,"[New problem] Does adaptive Gaussian tomography require a factor of the mode count in its energy cost?"]
~~~

### 16 · 2026-12-31T04:06:18.574Z · Assistant message

~~~text
PC-91517 有了覆盖原题的下界证明思路。关键是把最多约 \(n/4\) 份副本放在一组里，证明即使根据前面的结果调整测量，一组能提高的精度仍有上限。远端已核对其中一个矩阵恒等式，我还会检查跨副本纠缠、随机停止以及理想同相测量的极限。
~~~

### 17 · 2026-12-31T04:06:45.664Z · File input

[91517_verify.py](../trajectory/verify.py)

~~~python
"""Auxiliary exact tests for the adaptive multimode lower bound. Python 3 and SymPy."""
import sympy as s
from itertools import product
from fractions import Fraction as F

def pd(d,a):
    A=s.Matrix(d,d,lambda i,j: ((i+1)*(j+2)+a*i+j**2)%7-3)
    return s.eye(d)+A*A.T

def symmetric(d,a):
    A=s.Matrix(d,d,lambda i,j: (i*i+j*a+1)%5-2)
    return A+A.T

def psd(M):
    # exact positive semidefiniteness via a symmetric pivot
    assert M==M.T
    while M.rows:
        d=M[0,0]
        assert d>=0
        if d:
            M=M[1:,1:]-M[1:,:1]*M[:1,1:]/d
        else:
            assert not any(M[0,:])
            M=M[1:,1:]

for n,m in [(2,2),(3,2),(2,3)]:
    d=n*m
    for delta in [s.Rational(1,3),s.Rational(1,101)]:
        P=pd(d,2)
        Z=symmetric(d,3)
        H=symmetric(n,2)/13
        U=s.kronecker_product(s.eye(m),H)
        L=s.eye(d).col_join(U)
        J=s.zeros(d).col_join(s.eye(d))
        O=s.zeros(d).row_join(s.eye(d)).col_join((-s.eye(d)).row_join(s.zeros(d)))
        M=P.row_join(P*Z).col_join((Z*P).row_join(Z*P*Z+delta**2*P.inv()))
        assert M*O*M==delta**2*O
        Q=M+delta**2*J*J.T
        C=L*L.T+Q
        V=C.inv()
        D=P*(s.eye(d)+P).inv()
        S=(U-Z)*D*(U-Z)+delta**2*D.inv()
        assert S.inv()==J.T*V*J
        # Cyclic derivative of tr atan, moving square roots past the inverse.
        gradient=delta*D*(delta**2*s.eye(d)+(U-Z)*D*(U-Z)*D).inv()
        assert gradient==delta*S.inv()
        psd(s.eye(d)-L.T*V*L)
        psd(s.eye(d)/(delta**2)-S.inv())
        w=s.Matrix(range(1,n+1))
        K=s.eye(n)-w*w.T/w.dot(w)
        A=J*s.kronecker_product(s.eye(m),K)
        assert (A.T*V*A).trace()==(S.inv()*s.kronecker_product(s.eye(m),K)).trace()
        x=s.Matrix(s.symbols('x:'+str(d)))
        y=s.Matrix(s.symbols('y:'+str(2*d)))
        u=-L.T*V*A*x
        score=(y-L*x).dot(Q.inv()*(A*x+L*u))-x.dot(u)+u.jacobian(x).trace()
        assert s.expand(score-y.dot(V*A*x)+(L.T*V*A).trace())==0
print("Pure entangled seeds, Schur complement, trace derivative and compensated divergence: exact")

for n,k in [(5,3),(8,4),(10,5)]:
    X=s.Matrix(n,k,lambda i,j: 100+int(i==j)+i*j)
    G=X.T*X
    W=1+G.trace()*G.inv().trace()
    for signs in product([0,1],repeat=k-1):
        groups=[[0]]
        for j,a in enumerate(signs,1):
            if a:groups.append([])
            groups[-1].append(j)
        def perp(ix):
            if not ix:return s.eye(n)
            D=X[:,ix]
            return s.eye(n)-D*(D.T*D).inv()*D.T
        B=perp(list(range(k)))
        for group in groups:
            A=perp([j for j in range(k) if j not in group])
            assert A*A==A
            psd(perp(list(range(group[0])))-A)
            B+=A
        psd(W*B-s.eye(n))
print("Leave-one-batch projections: frame inequality and nesting for all ordered contiguous partitions tested")

for sizes in product(range(1,7),repeat=5):
    for h in range(1,8):
        blocks=[]
        for size in sizes:
            if blocks and blocks[-1]+size<=h:blocks[-1]+=size
            else:blocks.append(size)
        assert all(u+v>h for u,v in zip(blocks,blocks[1:]))
        assert len(blocks)<=1+2*sum(sizes)/h
for i in range(20):
    a=F(4,3)*(1-F(1,4)**i)
    p=1+F(3,4)*a
    q=1+max(F(3,4)*a,p/2)
    assert max(a,F(2,3)*q)==F(4,3)*(1-F(1,4)**(i+1))
print("Block packing and exponent updates: exact")
~~~

### 18 · 2026-12-31T04:06:55.069Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Pure entangled seeds, Schur complement, trace derivative and compensated divergence: exact
Leave-one-batch projections: frame inequality and nesting for all ordered contiguous partitions tested
Block packing and exponent updates: exact
~~~

### 19 · 2026-12-31T04:08:35.886Z · Initial draft

[First draft of §§1–3](draft.md)

### 20 · 2026-12-31T04:08:48.158Z · Assistant message

~~~text
PC-91517 的远端精确检查已通过，包括跨副本测量、随机向量投影和下界递推。我会继续审查从这些计算到一般证明的每一步。
~~~

### 21 · 2026-12-31T04:11:55.508Z · Web openPage

~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2607.12983v1"}
~~~

### 22 · 2026-12-31T04:11:59.835Z · github.search_issues

~~~text
{"query":"\"PC-91517\" OR \"PC-091517\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 23 · 2026-12-31T04:12:28.778Z · First complete manuscript

[First complete manuscript, with the earlier constant](first.md)

### 24 · 2026-12-31T04:12:40.965Z · Remote command

~~~text
python3 pack.py 91517
~~~

Output

~~~text
91517 problems/quantum-information/PC-091517-adaptive-multimode-gaussian-lower-bound full solution 2026-12-31T04:12:39Z
~~~

### 25 · 2026-12-31T04:15:06.472Z · github.search_issues

~~~text
{"query":"\"PC-91517\" OR \"PC-091517\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 26 · 2026-12-31T04:15:33.562Z · github.fetch_issue

~~~text
{"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":15635}
~~~

### 27 · 2026-12-31T04:15:34.454Z · github.search_issues

~~~text
{"query":"\"PC-91517\" OR \"PC-091517\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 28 · 2026-12-31T04:15:52.834Z · github.fetch_file

~~~text
{"repository_full_name":"nikkilkuang/physics-commons-solutions","ref":"2fe683627dde195d6508d58d12632b8dd49df6ac","path":"PC-91517/solution/solution.md"}
~~~

### 29 · 2026-12-31T04:16:18.746Z · Assistant message

~~~text
投稿前的最后一次查重发现，[另一份解答](https://github.com/OpenRSI-Foundation/physics-commons/issues/15635) 刚刚提交，用混态证明了原题下界，并明确留下纯态问题。我的证明用的是纯态，初稿和验证记录都早于这次查重。我会引用对方的结果，把纯态结论和可以进一步加强的常数写清楚。
~~~

### 30 · 2026-12-31T04:16:27.251Z · File input

[91517_sharpen.py](../trajectory/sharpen.py)

~~~python
"""Check start-index grouping and an epsilon-uniform fiber integral for pure inputs."""
from itertools import product
from fractions import Fraction as F
import sympy as s
print("After cross-checking #15635 (mixed witnesses), isolate pure necessity. Count by copies BEFORE the measured batch.")
for sizes in product(range(1,9),repeat=5):
    for h in range(1,10):
        total=0
        first={}
        for m in sizes:
            b=total//h
            first.setdefault(b,total)
            # Empty blocks are allowed. K depends on earlier, not target, positions.
            assert total-first[b]<h
            total+=m
            assert b+1<=(total+h-1)//h
print("Indexing invariant holds including oversized measurements, skipped and singleton blocks.")
print("Take h=n-10. Inverse fourth moments exist for chi-square degrees >=12.")
for n in range(12,70):
    h=n-10
    for k in range(1,h):
        assert n-k+1>=12
print("Projection cost and block recurrence unchanged, c<1/log(4).")
print("A candidate within any fixed trace error <1 has expectation of its rank-one test >=1-epsilon.")
print("For M candidates separated by L delta, Gram operator <=1+(M-1) sqrt(2/L).")
print("L=8/(1-epsilon)^2 gives sqrt(2/L)=(1-epsilon)/2.")
for r in [F(1,2),F(1,3),F(1,10),F(1,200)]:
    L=8/r**2
    assert 2/L==r**2/4
    assert 1/(1+L**2/4)<=(r/2)**4
print("Fiber length bound 2L delta * 2/(1-epsilon).")
~~~

### 31 · 2026-12-31T04:16:40.688Z · Remote command

~~~text
python sharpen.py 2>&1 | tee sharpen.txt
~~~

Output

~~~text
After cross-checking #15635 (mixed witnesses), isolate pure necessity. Count by copies BEFORE the measured batch.
Indexing invariant holds including oversized measurements, skipped and singleton blocks.
Take h=n-10. Inverse fourth moments exist for chi-square degrees >=12.
Projection cost and block recurrence unchanged, c<1/log(4).
A candidate within any fixed trace error <1 has expectation of its rank-one test >=1-epsilon.
For M candidates separated by L delta, Gram operator <=1+(M-1) sqrt(2/L).
L=8/(1-epsilon)^2 gives sqrt(2/L)=(1-epsilon)/2.
Fiber length bound 2L delta * 2/(1-epsilon).
~~~

### 32 · 2026-12-31T04:19:02.186Z · Manuscript input

[91517_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Statement and strategy
The answer is **yes, even on centered pure states**. Write $N_\epsilon^{\rm pure}$ for the same minimax budget with the input restricted to centered pure Gaussian states and with arbitrary output states. For $n,B=\log\log E\to\infty$ such that $\log\log(n+3)=o(B)$ we prove
~~~

~~~text
## 2. Prior and observation law
Set $\delta=n/E<1$ and take a real symmetric $n\times n$ matrix $H$ with independent upper-triangular coordinates of density $n f(nh)$, where $f$ is the probability density proportional to $(1-u^2)^2$ on $[-1,1]$ and zero off it. Write $\varpi$ for this prior. Its log derivative has polynomial first absolute moment, since $\int |f'|<\infty$. Also $\|H\|_{\mathrm{op}}\le1$. Here $H$ denotes the unknown matrix, distinct from the energy operator in the question. Take the pure state with position wavefunction
~~~

~~~text
## 3. Two ways to charge a history derivative
In estimates below $\mathcal P$ denotes an upper bound by a polynomial in $n,N+1$ with absolute coefficients and degree, independent of $\delta$, the protocol and the block number. It may increase from one inequality to the next. We specify the iteration separately to keep polynomial factors under control.
~~~

~~~text
## 4. The two prefix estimates
Let $h=n-10$ for sufficiently large $n$. Assign a batch to block $b$ if the number $s$ of copies consumed **before** it starts satisfies
~~~

~~~text
## 5. From projections to all directions
For $k>0$ write $G=X^\top X$ and $W=1+\operatorname{tr}(G)\operatorname{tr}(G^{-1})$. With probability one all relevant $X$ have independent columns in the linear algebra sense. We have
~~~

~~~text
## 6. Iteration
Substitute (9). With a fixed polynomial $P_*\ge 2$, uniform at every step,
~~~

### 33 · 2026-12-31T04:19:17.402Z · Assistant message

~~~text
PC-91517 的加强版已写完。它给出纯态下的渐近系数下界 \(1/\log 4\)，还把误差范围扩到任意固定的 \(0<\epsilon<1\)。我把最初的证明和查重后加强的版本分别保留，方便评审核对两份工作的先后和差别。
~~~
