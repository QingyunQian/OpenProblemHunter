# Research session · PC-91695

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 18:48:40 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/4584.json) · PC-091695

Let $|T\rangle=(|0\rangle+e^{i\pi/4}|1\rangle)/\sqrt2$. Input $j$ is $|T\rangle$ with probability $1-p_j$ and $Z|T\rangle$ otherwise, independently for $j=1,\ldots,15$. Fix the error cap $\delta=1/100$ and a known spread bound $1\le r<\infty$. The rates are unknown but satisfy
$$
0<p_{\min}=\min_j p_j,\qquad p_{\max}=\max_j p_j\le\min(\delta,rp_{\min}).
$$
For each $r$ one fixes a finite protocol allowing Clifford gates, stabilizer ancillas, Pauli measurements, classical randomness, adaptive control and postselection. It must accept with positive probability on every allowed input and return one qubit upon acceptance. No uniform success floor is imposed. Its loss is the supremum over allowed rates of $p_{\rm out}/p_{\min}$, where $p_{\rm out}$ is the conditional output infidelity to $|T\rangle$.

**For every such $r$, is the infimum of the loss over these protocols equal to that of the standard Reed–Muller 15-to-1 protocol?** In the latter protocol, label the inputs by the nonzero four-bit strings. Accept if the bitwise XOR of the labels of flipped inputs is zero. The logical output has a phase error exactly for an odd number of flips among accepted patterns.

## 2027-01-01 18:37:13 UTC · Literature search and source inspection

```text
15-to-1 Reed Muller heterogeneous distillation cap stabilizer polytope error rate 2612.45627
site:github.com/OpenRSI-Foundation/physics-commons "PC-91695" solution
https://arxiv.org/abs/2612.45627
https://arxiv.org/abs/2612.10263
Distilling Magic States from Heterogeneous Inputs (https://zga-arxiv.unionpdf.com/pdf/2612.45627#page=2)
Distilling Magic States from Heterogeneous Inputs (https://zga-arxiv.unionpdf.com/pdf/2612.45627#page=1)
Distilling Magic States from Heterogeneous Inputs (https://zga-arxiv.unionpdf.com/pdf/2612.45627#page=18)
Distilling Magic States from Heterogeneous Inputs (https://zga-arxiv.unionpdf.com/pdf/2612.45627#page=3)
Distilling Magic States from Heterogeneous Inputs (https://zga-arxiv.unionpdf.com/pdf/2612.45627#page=20)
Magic State Distillation | KetQat (https://ketqat.com/commons/knowledge/magic-state-distillation)
Distilling Magic States from Heterogeneous Inputs (https://zga-arxiv.unionpdf.com/pdf/2612.45627#page=21)
Magic State Distillation - Quanta SDK (https://quanta.onmartech.com/api/qec/distillation/)
```

## 2027-01-01 18:45:56 UTC · Fixed-cap criterion

```text
A permutation-averaged accepted branch only has to undercut the benchmark at the single orbit (cap/r,cap,...,cap). For sufficiency dilute it into Reed–Muller. This requires a proof of strictness away from the orbit and a uniform bound near zero, where a branch by itself can misbehave. Compare the even and odd odds enumerators directly.
```

## 2027-01-01 18:46:11 UTC · Remote CPU check · test.py

```text
from fractions import Fraction as F
from math import comb
b=F(1,99)
print("upper constant odd numerator",float(sum(comb(15,k)*b**(k-3) for k in range(3,16))))
print("upper constant acceptance derivative",float(sum(comb(14,k-1)*b**(k-3) for k in range(3,16))))
print("upper constant acceptance times log derivative",float(sum(k*comb(15,k)*b**(k-3) for k in range(3,16))))
a=[0]*16
for x in range(32768):
    t=0
    for i in range(15):
        if (x>>i)&1:t^=i+1
    if t==0:a[bin(x).count("1")]+=1
print(a)
for r in [1,2,100,10000]:
    m=F(1,100*r)
    w=[cnt*b**k*((15-k)+k*m/(1-m)/b)/15 for k,cnt in enumerate(a)]
    p=sum(w[1::2])/sum(w)
    x,y=1-2*m,F(49,50)
    assert p==(1-(x*y**14+7*x*y**6+8*y**7)/(1+7*y**8+8*x*y**7))/2
    print(r, float(p/m))
assert F(1,2**48*15)>1024*F(1,2**64-1)

```

## 2027-01-01 18:46:22 UTC · Execution output · python3 test.py

```text
upper constant odd numerator 469.0995019697591
upper constant acceptance derivative 94.78099501969758
upper constant acceptance times log derivative 1421.714925295464
[1, 0, 0, 35, 105, 168, 280, 435, 435, 280, 168, 105, 35, 0, 0, 1]
1 0.003608768396532329
2 0.006491943871522909
100 0.28939489894532133
10000 28.86872217094588

```

## 2027-01-01 18:47:35 UTC · Endpoint strictness and cap check

```text
Use odds below 1/99. Comparing each of the fourteen other coordinates to the common high value, six triples avoid the minimum index. Count each lost product at most three times. A stabilizer overlap norm bound gives a simultaneous small cap independent of r if the first harmful weight is at most fourteen. Weight fifteen alone would force a T product into a proper stabilizer subspace.
```

## 2027-01-01 18:47:35 UTC · Manuscript and verification notes

## What suffices at the actual cap

Let $0<d\le1/100$, $r\ge1$, $m=d/r$, and $p_*=(m,d,\ldots,d)$. For every pure 16-qubit stabilizer vector $v$, use its first 15 legs as the input legs of a Kraus operator via vectorization, with the last leg the output. Normalize the Hilbert–Schmidt norm to one. For a flipped pattern $S$, write $a_S$ for the squared norm on that input and $b_S$ for the squared overlap of the output with $Z|T\rangle$. Put $A_j,B_j$ equal to the respective **sums** over weight $j$. Define
$$
 L(A)=\sum_{j=0}^{15} A_j z^j\left(1-\frac j{15}+\frac j{15}\frac{x}{z}\right),\quad
 z=\frac d{1-d},\quad x=\frac m{1-m}.
$$
Use $R$ for the weight enumerator of the accepted Reed–Muller patterns and $R_o$ for its odd part.

**Criterion.** Reed–Muller is minimax among the protocols in the question iff every $v$ with $B_0=0$ satisfies
$$
 L(B)L(R)-L(A)L(R_o)\ge0.
$$
The expression is quadratic or lower in $x$ at fixed $d$. Checking all finite spreads for one branch needs only the endpoints of $[0,z]$ and any interior minimum. A negative value at zero persists at positive $x$.

## Strictness of the bottleneck

Use unnormalized odds weights, and write $N,D$ for the odd and total accepted polynomials. For any batch of minimum $l$, put $b=\min(d,rl)/(1-\min(d,rl))$. Hold one minimum fixed. Replace all fourteen other odds $y_i$ by $b$, using stars for the resulting polynomials. Among the 35 triples of nonzero four-bit labels summing to zero, each nonminimum index lies on six avoiding the designated minimum. For such a triple the loss from $b^3$ is at least $b^2/3$ times the sum of its three deficits. Thus
$$
 N_*-N\ge2b^2\sum_i(b-y_i),\quad
 D_*-D\le95 b^2\sum_i(b-y_i),\quad N_*\le470b^3.
$$
The latter bounds follow by including every subset of size at least three in the derivative and numerator, respectively, at $b\le1/99$. Since $D_*\ge1$ and $95\cdot470/99^3<2$, the ratio increases strictly unless all these odds already equal $b$.

For $l\le m$ scale all probabilities along $(l,rl,\ldots,rl)$. The logarithmic derivative with respect to $l$ of each odds factor, in log-log units, lies between 1 and $100/99$. Hence $d\log N/d\log l\ge3$, whereas $d\log D/d\log l\le(100/99)1422 b^3<1$. The loss increases strictly. Above $m$, only the low probability changes. Its contribution to $N$ is at most $7b^3+\sum_{j\ge4}\binom{14}{j-1}b^j<12b^3$, whereas $N\ge28 b^3$ from triples avoiding it. Thus the logarithmic derivative of $N$ is below one and that of $D$ is nonnegative. This proves uniqueness up to permutation, including $r=1$.

## Why a branch beating this one batch suffices

Stabilizer circuits refined by measurement results and computational-basis measurements on discarded qubits have pure stabilizer Choi vectors on each nonzero branch, by applying them to half Bell pairs. Conversely, prepare $v$ and postselect Bell projections onto its input legs. The resulting fixed scale cancels in the conditional error. Random input permutations give the displayed $L$ formula by counting the probability $j/15$ that the exceptional input belongs to the error pattern.

A finite-loss protocol must have zero accepted error on the clean input by taking equal rates to zero. Positivity imposes this on each branch of positive weight. Permutation averaging preserves a worst-case upper bound by averaging the linear inequalities between error and acceptance. At $p_*$ the symmetrized error is an acceptance-weighted average. This proves necessity of a strictly better branch for any strict improvement.

Conversely, dilute such a symmetrized branch into Reed–Muller with a small positive randomization probability. In a neighborhood of all permutations of $p_*$ the branch itself has strictly smaller loss than the benchmark maximum. Elsewhere the benchmark has strict slack on compact sets. At minimum $l\downarrow0$ the new branch's unconditioned error divided by $l$ is bounded by $15r$ after physical normalization, since at least one flip is needed. The base acceptance is bounded below by $(1-d)^{15}$, and its loss tends uniformly to zero there. Thus the mixture loss converges uniformly to the base loss as the mixing weight goes to zero. Choose that weight sufficiently small off the neighborhoods. On the neighborhoods use continuity and compactness away from zero to obtain a strict improvement in the supremum. No positive success requirement on the better branch at the clean point was used.

## A uniform interval in the cap

Use the branch classification stated on the problem page from Gao, Yuan and Yao, including the exclusion of cubic suppression on 14 inputs. Write $j,k$ for the first accepting and first harmful weights. There is a harmful pattern of weight at most 14. Indeed the contraction with the bad output cannot vanish, as a stabilizer marginal is mixed maximally or pure stabilizer. If only the all-flipped pattern contributed, the contracted vector would be a conjugated product of 15 magic states. But at least 14 independent stabilizers of $v$ act trivially on the last leg, by the two-bit Pauli restriction map, and such a product is no nonidentity Pauli eigenvector.

Prefixing a minimum accepting pattern gives clean acceptance and order at least $k-j$. Order four would give cubic order after mixing one input maximally. In the cubic case the classified rule is Reed–Muller up to the stated equivalences. If $j>0$, a harmful triple through a prefixed position would give an original harmful pattern of weight at most $j+1$. Thus the only remaining competitors have $k-j\le2$.

Every nonzero $b_S$ is at least $2^{-48}$. It is a 16-qubit stabilizer projector expectation on a product of equatorial magic states, conjugating input legs. Its Pauli expansion gives $2^{24}b_S\in\mathbb Z[\sqrt2]$. Galois conjugation flips the signs of all nonzero one-site transverse expectations and again gives a physical product-state probability in $[0,1]$. Taking the nonzero integer norm proves the bound. Since $\sum A_j=1$ and $k\le14$,
$$
 L(B)/L(A)\ge 2^{-48}z^{k-j}/15\ge2^{-48} z^2/15 .
$$
Reed–Muller gives at most $470z^3$, strictly smaller for $d\le2^{-64}$. The proof is uniform even as $r$ becomes arbitrarily large. The overlap floor is too small to conclude at the requested cap.

Run [test.py](../test.py) to reconstruct the count and the numerical constants by exact rational arithmetic.

Verified all 32,768 accepted/rejected pattern decisions, the elementary coefficient overestimates, and four exact rational comparisons with the benchmark formula. This is not an exhaustive stabilizer search.

## 2027-01-01 18:48:44 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 18:48:58 UTC · Scope after checks

Equivalence at the specified 1/100 cap to finite quadratic tests on pure stabilizer states, and a proof of optimality at an explicit smaller cap simultaneously for every finite spread.

Verified all 32,768 accepted/rejected pattern decisions, the elementary coefficient overestimates, and four exact rational comparisons with the benchmark formula. This is not an exhaustive stabilizer search.
