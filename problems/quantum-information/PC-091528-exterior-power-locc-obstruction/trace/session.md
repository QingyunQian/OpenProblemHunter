# PC-91528 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15292) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

The initial inequality for path decompositions did not settle the problem. The message on the alternating third power marks the change of approach. The exterior-power file gives the general construction. The design search was exploratory. The proof in the manuscript uses a finite phase average. The verification input and output can be compared with the separate run markers.

## Session events

### 01 · 2026-12-31T04:35:34.069Z · github.search_issues

~~~text
{"query":"\"PC-91528\" OR \"PC-091528\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T04:35:58.590Z · Web openPage

~~~text
{"type":"openPage","url":"https://raw.githubusercontent.com/Multi-DAC/releases/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-unbounded-gap/documentation/main.pdf"}
~~~

### 03 · 2026-12-31T04:36:04.284Z · Web openPage

~~~text
{"type":"openPage","url":"https://raw.githubusercontent.com/Multi-DAC/releases/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-breakdown-and-gap/documentation/main.pdf"}
~~~

### 04 · 2026-12-31T04:36:04.798Z · Web search

~~~text
{"type":"search","query":null,"queries":["unrestricted spectral point 1/3 crossing cuts multipartite Bugár Vrana E38 2026 upper functional Multi-DAC paper 4","quantum spectral points alpha LOCC unbounded gap breakdown crossing cuts four party 2026 arxiv December exactly open 1/3"]}
~~~

### 05 · 2026-12-31T04:36:31.754Z · Web openPage

~~~text
{"type":"openPage","url":"https://open-quantum-problems.vercel.app/p/E38"}
~~~

### 06 · 2026-12-31T04:36:46.119Z · github.fetch_file

~~~text
{"repository_full_name":"Multi-DAC/releases","ref":"19a9440db03d0e3b28f65574774d769741f61b3e","path":"quant-ph/alpha-locc-unbounded-gap/documentation/main.tex"}
~~~

### 07 · 2026-12-31T04:36:46.849Z · github.fetch_file

~~~text
{"repository_full_name":"Multi-DAC/releases","ref":"19a9440db03d0e3b28f65574774d769741f61b3e","path":"quant-ph/alpha-locc-breakdown-and-gap/documentation/main.tex"}
~~~

### 08 · 2026-12-31T04:36:47.875Z · github.fetch_file

~~~text
{"repository_full_name":"Multi-DAC/releases","ref":"f287fadb","path":"quant-ph/alpha-locc-pullbacks-and-hypercube/documentation/main.tex"}
~~~

### 09 · 2026-12-31T04:42:54.553Z · File input

[91528_outline.py](../trajectory/outline.py)

~~~python
"""Record the obstruction for the entire equal-weight interval."""
print("Reference can be any unit vector flat on the two crossing cuts and singletons.")
print("For a term with middle AB, a,d are local support ranks of the leaves. On the other cut S<=r_A*r_D.")
print("Put w=(teleport cost/reference)^(1/(1+alpha)). Kill a term if one leaf uses less than w of the reference singleton rank.")
print("All discarded terms together lose <= sum w against the reference. The single-party orthogonal projections are simultaneous and preserve both flattening operator bounds.")
print("For the others, Holder gives w^((1+alpha)/(2alpha))*(S/ad)^((1-alpha)/(4alpha)) <= w.")
print("Refine via Frobenius interpolation, exponent 2(1-alpha). Include every tree by choosing nonadjacent leaves on a crossing cut.")
print("Possible extension to coherent LOCC branches: weight by norms of individual summands after product Kraus operation, then apply Minkowski.")
~~~

### 10 · 2026-12-31T04:43:29.820Z · Remote command

~~~text
python outline.py 2>&1 | tee outline.txt
~~~

Output

~~~text
Reference can be any unit vector flat on the two crossing cuts and singletons.
For a term with middle AB, a,d are local support ranks of the leaves. On the other cut S<=r_A*r_D.
Put w=(teleport cost/reference)^(1/(1+alpha)). Kill a term if one leaf uses less than w of the reference singleton rank.
All discarded terms together lose <= sum w against the reference. The single-party orthogonal projections are simultaneous and preserve both flattening operator bounds.
For the others, Holder gives w^((1+alpha)/(2alpha))*(S/ad)^((1-alpha)/(4alpha)) <= w.
Refine via Frobenius interpolation, exponent 2(1-alpha). Include every tree by choosing nonadjacent leaves on a crossing cut.
Possible extension to coherent LOCC branches: weight by norms of individual summands after product Kraus operation, then apply Minkowski.
~~~

### 11 · 2026-12-31T04:44:20.072Z · Assistant message

~~~text
第 20 题在研究 [PC-91528](https://github.com/OpenRSI-Foundation/physics-commons/issues/15292)。我找到了一条不等式，能处理已有论文明确留下的情形，包括每个分解项分别选择局部维数。它可以排除一类寻找反例的方法，能否判定谱点本身存在还需要另证。
~~~

### 12 · 2026-12-31T04:51:07.873Z · Assistant message

~~~text
第 20 题有了更直接的进展。我找到了一种用三阶反对称子空间构造反例的方法，初步推导能排除原题区间左端的一段参数。我会先验证所有边缘态的平坦性、转化概率和常数，再决定能把结论写到哪里。
~~~

### 13 · 2026-12-31T04:51:14.432Z · Web search

~~~text
{"type":"search","query":null,"queries":["\"antisymmetric\" \"LOCC\" \"spectral\" crossing cuts square 1/3 Multi DAC Dec 2026 wedge three fermions Vrana alpha","site:github.com \"alpha-locc\" \"antisymmetric\" \"1/3\" 2026 crossing Multi-DAC entanglement spectrum upper bounds","\"E38\" \"Vrana\" 1/3 crossing threshold square LOCC spectral points four party problem December 2026"]}
~~~

### 14 · 2026-12-31T04:53:34.997Z · Web search

~~~text
{"type":"search","query":null,"queries":["existence designs Keevash theorem divisibility r q Steiner system theorem 1.4 arxiv Keevash","Rödl theorem partial Steiner systems pack m-sets q r design nibble theorem arXiv optimal covering limit","antisymmetric LOCC crossing bipartition \"Steiner\" 2026 alpha spectral point equal weights fermions Vrana E38 spectral points Multi-DAC"]}
~~~

### 15 · 2026-12-31T04:54:21.554Z · File input

[91528_exterior.py](../trajectory/exterior.py)

~~~python
"""Research note at the exterior-power construction. No search over alpha."""
print("Use m fermion slots at B and D, one at C. A purifies the whole (2m+1)-wedge.")
print("BC and CD have flat rank binom(d,m+1), versus d*binom(d,m) on a diagonal target.")
print("Use that the signed permutations on V twirl the (2m+1)-wedge exactly, to prepare any state in A tensor that wedge by finite LOCC.")
print("Take Phi = EPR_AC tensor eta_BD in wedge 2m. (2m+1)P Phi=Phi-sum Swap_{iC} Phi.")
print("Each correction has a cheap AB or AD cut, rank <= binom(d,m-1), and is prepared along a 3-edge path.")
print("Highly entangled eta could use Steiner systems. Simpler: Haar in the wedge gives expected purity <=2/binom(d,m), so filter to a constant fraction of full rank at constant probability.")
print("One coherent erasure with probabilities 1/2 and 1/(4m) suffices. Main cost ratio O(m^(2alpha-1)). Take d large after m. Thus no order in the entire open window.")
~~~

### 16 · 2026-12-31T04:54:58.550Z · Remote command

~~~text
python exterior.py 2>&1 | tee exterior.txt
~~~

Output

~~~text
Use m fermion slots at B and D, one at C. A purifies the whole (2m+1)-wedge.
BC and CD have flat rank binom(d,m+1), versus d*binom(d,m) on a diagonal target.
Use that the signed permutations on V twirl the (2m+1)-wedge exactly, to prepare any state in A tensor that wedge by finite LOCC.
Take Phi = EPR_AC tensor eta_BD in wedge 2m. (2m+1)P Phi=Phi-sum Swap_{iC} Phi.
Each correction has a cheap AB or AD cut, rank <= binom(d,m-1), and is prepared along a 3-edge path.
Highly entangled eta could use Steiner systems. Simpler: Haar in the wedge gives expected purity <=2/binom(d,m), so filter to a constant fraction of full rank at constant probability.
One coherent erasure with probabilities 1/2 and 1/(4m) suffices. Main cost ratio O(m^(2alpha-1)). Take d large after m. Thus no order in the entire open window.
~~~

### 17 · 2026-12-31T04:55:01.206Z · Web search

~~~text
{"type":"search","query":null,"queries":["\"LOCC\" \"exterior power\" spectral points antisymmetric projector entanglement alpha 1/2 Vrana weights OpenRSI 91528","\"PC-91528\" four-party LOCC orders Multi-DAC solved crossing cuts"]}
~~~

### 18 · 2026-12-31T04:55:02.402Z · github.search_issues

~~~text
{"query":"\"PC-91528\" OR \"PC-091528\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 19 · 2026-12-31T04:55:03.728Z · Assistant message

~~~text
现在有了覆盖整个 \(1/3\leq\alpha<1/2\) 的反证。把两个实验室各自持有的反对称因子数增到 \(m\)，可以让主要代价按 \(m^{2\alpha-1}\) 衰减，而目标态的代价有固定正下界。我会重点检查这里有没有漏掉成功概率、辅助维数或额外假设。
~~~

### 20 · 2026-12-31T04:55:52.255Z · File input

[91528_verify.py](../trajectory/verify.py)

~~~python
"""PC-91528. Finite checks, with the last part in rational arithmetic.
All ranks are computed in the full, ordered tensor slots, without a
restriction to symmetry sectors. Slot order in the arrays is A,B,D,C.
"""
from itertools import permutations, combinations, product
from math import factorial, comb, sqrt, ceil
from fractions import Fraction as Q
import numpy as np

def parity(seq):
    return (-1)**sum(x > y for k, x in enumerate(seq) for y in seq[k+1:])

def wedge(d, k):
    w = np.zeros((d,)*k+(comb(d,k),))
    for i, s in enumerate(combinations(range(d), k)):
        for p in permutations(s):
            w[p+(i,)] = parity(p) / sqrt(factorial(k))
    return w.reshape(d**k, -1)

def flat(t, keep):
    rest = [i for i in range(t.ndim) if i not in keep]
    size = int(np.prod([t.shape[i] for i in keep]))
    a = t.transpose(tuple(keep)+tuple(rest)).reshape(size, -1)
    if a.shape[0] > a.shape[1]:
        a = a.T
    return a

def spectrum(t, keep):
    a = flat(t, keep)
    e = np.linalg.eigvalsh(a.dot(a.conj().T))
    assert e[0] >= -1.e-11
    return e[e > 1.e-11]

def test(m, d):
    r, L, K = 2*m+1, comb(d,m), comb(d,2*m)
    N, R = comb(d,r), comb(d,m+1)
    H = d**m
    U, W = wedge(d,2*m), wedge(d,r)
    close = lambda x,y: np.testing.assert_allclose(x,y,rtol=1.e-10,atol=1.e-11)
    close(U.T.dot(U), np.eye(K))
    close(W.T.dot(W), np.eye(N))
    # A' purifies B,D,C. Test all 14 nontrivial marginals.
    source = W.T.reshape(N,H,H,d)/sqrt(N)
    for j in (1,2,3):
        for s in combinations(range(4),j):
            keep = [i for i in (1,2,3) if (i not in s if 0 in s else i in s)]
            rk = comb(d,sum([0,m,m,1][i] for i in keep))
            e = spectrum(source,s)
            assert len(e) == rk
            close(e, np.ones(rk)/rk)
    # Reduced projectors in the purity computation.
    u = U.reshape(H,H,K)
    for side in (0,1):
        F = u.swapaxes(0,side).reshape(H,-1)
        e = np.linalg.eigvalsh(F.dot(F.T))
        close(e[-L:], np.full(L,K/L))
        close(e[:-L], 0.)
    rng = np.random.default_rng(42021+m)
    for _ in range(100):
        eta = U.dot(rng.choice([1.,-1.,1j,-1j],size=K))/sqrt(K)
        p = spectrum(eta.reshape(H,H),[0])
        if p.dot(p) <= 2/L+1.e-12:
            break
    assert p.dot(p) <= 2/L+1.e-12
    V, s, Vh = np.linalg.svd(eta.reshape(H,H))
    keep = (s*s >= 1/(2*L))
    k = int(keep.sum())
    assert 8*k >= L
    f = V[:, keep].conj().T / (s[keep,None]*sqrt(2*L))
    assert np.linalg.norm(f,ord=2) <= 1.+1.e-10
    a = f.dot(eta.reshape(H,H))
    close(a.dot(a.conj().T), np.eye(k)/(2*L))
    # Implement the swaps on individual physical slots.
    phi = np.einsum('ac,bd->abdc', np.eye(d)/sqrt(d),eta.reshape(H,H))
    adj = []
    for j in range(1,r):
        y = phi.reshape((d,)*(r+1)).swapaxes(j,r).reshape(phi.shape)
        cut = [0,1] if j <= m else [0,2]
        leaf = 2 if j <= m else 1
        assert len(spectrum(y,cut)) <= comb(d,m-1)
        assert len(spectrum(y,[leaf])) <= L
        close(np.linalg.norm(y), 1.)
        adj.append(y)
    coeff = phi.reshape(d,-1).dot(W)
    T = (r*coeff.dot(W.T)).reshape(phi.shape)
    close(T+sum(adj),phi)
    close(np.linalg.norm(T)**2, r*(1-2*m/d))
    # Exact deterministic preparation: check the diagonal and permutation
    # averages independently, then enumerate the entire protocol at d=4.
    z = coeff / np.linalg.norm(coeff)
    subsets = list(combinations(range(d),r))
    idx = {s:i for i,s in enumerate(subsets)}
    signs = np.array([[np.prod([x[j] for j in s]) for s in subsets]
                      for x in product((-1,1),repeat=d)])
    close(signs.T.dot(signs), 2**d*np.eye(N))
    total, avg = np.zeros((N,N),complex), np.zeros(N)
    for pi in permutations(range(d)):
        M = np.zeros((N,N))
        for i,S in enumerate(subsets):
            b = [pi[x] for x in S]
            M[idx[tuple(sorted(b))],i] = parity(b)
        avg += (M*M).dot(np.sum(abs(z)**2,axis=0))
        if d == 4:
            for eps in signs:
                G = M*eps
                kg = sqrt(N/(2**d*factorial(d)))*z.dot(G.T)
                total += kg.conj().T.dot(kg)
                close(kg.dot(G)/sqrt(N), z/sqrt(2**d*factorial(d)))
    close(avg/factorial(d), np.ones(N)/N)
    if d == 4:
        close(total, np.eye(N))
    # Coherent erasure after the Fourier phases have been corrected.
    prob = np.array([.5]+[1/(4*m)]*(2*m))
    flagged = np.stack([T]+adj,axis=0)/np.sqrt(prob[:,None,None,None,None])
    close(np.tensordot(np.sqrt(prob),flagged,axes=1),phi)
    print(f"m={m} d={d} source_dim={N} BC=CD={R} L={L} filter_rank={k} "
          f"swap_rank_cap={comb(d,m-1)} norm_sq={np.linalg.norm(T)**2:.9g} OK")

test(1,4)
test(2,6)
# Rational checks on the uniform estimates. No large spaces are allocated.
assert 6 < 3**2 and 4**4*2 < 5**4 and Q(3+5,128)==Q(1,16)
for alpha in (Q(1,3),Q(2,5),Q(9,20),Q(49,100),Q(4999,10000)):
    t = ceil(7/(1-2*alpha))
    assert (1-2*alpha)*t >= 7 and Q(5,4)*t >= 7
    print(f"alpha={alpha} log2(m)={t} log2(d)={6*t} upper < 1/16 <= lower")
print("All finite checks passed.")
~~~

### 21 · 2026-12-31T04:55:57.455Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
m=1 d=4 source_dim=4 BC=CD=6 L=4 filter_rank=2 swap_rank_cap=1 norm_sq=1.5 OK
m=2 d=6 source_dim=6 BC=CD=20 L=15 filter_rank=8 swap_rank_cap=6 norm_sq=1.66666667 OK
alpha=1/3 log2(m)=21 log2(d)=126 upper < 1/16 <= lower
alpha=2/5 log2(m)=35 log2(d)=210 upper < 1/16 <= lower
alpha=9/20 log2(m)=70 log2(d)=420 upper < 1/16 <= lower
alpha=49/100 log2(m)=350 log2(d)=2100 upper < 1/16 <= lower
alpha=4999/10000 log2(m)=35000 log2(d)=210000 upper < 1/16 <= lower
All finite checks passed.
~~~

### 22 · 2026-12-31T04:56:13.053Z · Assistant message

~~~text
152 上的两组小维数复验通过了。程序逐一检查了 14 个非平凡边缘态、交换项的秩和成功概率，并在最小例子里枚举了全部 384 个测量结果。一般情形我会写成有限维证明，给出每个 \(\alpha\) 对应的显式参数选择。
~~~

### 23 · 2026-12-31T04:57:11.280Z · Assistant message

~~~text
证明里最容易出错的一点是，目标向量未必满足题目要求的平坦性。我改用一次局部筛选，直接从成功概率推出 \(1/16\) 的下界。这样只需要对确实满足条件的输入和输出使用题设公式。
~~~

### 24 · 2026-12-31T04:57:57.576Z · Manuscript input

[91528_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Strategy and scope
Let $b=AB|CD$ and $c=AD|BC$. Put $g=(1-\alpha)/2$. For a unit vector flat on all its subsystems the required value is $(r_b r_c)^g$. In particular a normalized maximally entangled pair of rank $s$ on a side of the square $ABCD$ has value $s^g$, since it crosses one of the two cuts. On a diagonal the value is $s^{2g}$.
~~~

~~~text
## 2. Two finite operations
We recall the specific consequences we need and give the protocols to track every norm factor. All vector sums below are in a common space after local embeddings. A maximally entangled pair is normalized.
~~~

~~~text
## 3. A flat resource and its deterministic outputs
Fix positive integers $m,d$ with $d>2m$. Use the ordinary complex tensor product of copies of $V=\mathbb C^d$. Write
~~~

~~~text
## 4. An alternating vector entangled across its middle split
There is a unit $\eta\in W_{2m}\subset V_B^{\otimes m}\otimes V_D^{\otimes m}$ with
~~~

~~~text
## 5. One projection and the cost of the corrections
For $1\le i\le 2m$ let $S_i$ exchange slot $i$ with the last slot $C$. Antisymmetry of $\eta$ in the first $2m$ slots gives the exact vector identity
~~~

~~~text
## 6. Finite contradiction at every requested order
Apply (1) to $\Phi=T+\sum_iY_i$, with $p_0=1/2$ and $p_i=1/(4m)$ for $1\le i\le 2m$. Equations (6), (8), (9) force
~~~

### 25 · 2026-12-31T04:58:19.285Z · Remote command

~~~text
python3 pack.py 91528
~~~

Output

~~~text
91528 problems/quantum-information/PC-091528-exterior-power-locc-obstruction full solution 2026-12-31T04:58:17Z
~~~
