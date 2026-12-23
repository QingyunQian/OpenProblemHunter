# A single finite-block cutoff for two-way distillable entanglement

For [PC-90574](https://github.com/OpenRSI-Foundation/physics-commons/issues/4151) let $D$ be the rate in the question. We reduce computability to a dimension-only modulus for **one explicit sequence of finite real algebraic optimizations**. The sequence needs no outer limit over communication at a fixed block size. Even the permitted depth of classical interaction can grow arbitrarily slowly.

Fix any computable nondecreasing unbounded integer function $`r(n)\ge1`$, for example $`1+\lfloor\log_2\log_2(n+2)\rfloor`$. Fix $`b=\lceil\log_2\max(2,d_A,d_B)\rceil`$. For $1\le k\le bn$ maximize the Bell overlap $F$ with $k$ pairs on $n$ input copies over trees with at most $`r(n)`$ one-party message stages, each with at most $2^{n^2}$ outcomes, followed by local channels. Write

$$
 B_n(\rho)=\max\left(0,\ \max_k\frac{k-1-2k(1-F_{n,k}(\rho))}{n}\right),
 \qquad A_N=\max_{n\le N}B_n .
$$

**Results.** $`B_n\to D`$ even without the running maximum, uniformly on each fixed-dimensional state space. The original Turing machine exists if and only if there is a computable $`N(d_A,d_B,m)`$ such that

$$
 \sup_{\rho}\big(D(\rho)-A_N(\rho)\big)\le 2^{-m}.
$$

Equivalently it suffices that the single mean rate in Section 4 be upper semicomputable. We prove these equivalences, leaving existence of the effective cutoff open.

## 1. Finite algebraic optimization

For each party with input dimension $`p=d_i^n`$, private environments can be kept coherently between messages, purifying all unannounced Kraus indices. At each public history the cumulative local linear map has range of dimension at most $p$, so identify its range isometrically with a subspace of $\mathbb C^p$. Restrict the next instrument to that subspace and extend on the orthogonal complement to preserve completeness. Thus one $`p`$-by-$`p`$ matrix per announced outcome suffices until the final channels, which have ordinary finite Choi descriptions. The product of the two cumulative local maps along a leaf acts on the input, with the two terminal channels then applied. This argument allows conditional choices of speaker and local operations, including private memory.

There are only finitely many bounded tree shapes. Completeness, positivity, and the overlap objective are real polynomial constraints or expressions using real and imaginary parts. The feasible sets are compact. Real closed field quantifier elimination gives the algebraic optimum for rational entries and decides quantified inequalities over arbitrary states. This does not optimize over the closure of unbounded-round LOCC.

## 2. Convergence with slow interaction growth

Twirling the output to isotropic form keeps its overlap $F$, gives a maximally mixed marginal, and gives joint entropy $`h_2(F)+(1-F)\log_2(4^k-1)\le 1+2k(1-F)`$. By [Devetak and Winter's hashing inequality](https://arxiv.org/abs/quant-ph/0306078), each score lower bounds $D$ in the sense $`B_n\le D`$. All auxiliary distillation steps here are paid for in the operational conversion with repeated independent blocks.

For the reverse direction fix a state and a rate strictly below $D$. The case $D=0$ needs no argument. By the definition choose one sufficiently good finite block of length $s$, with output $`k_0`$ and fidelity high enough that its twirled coherent information divided by $s$ strictly exceeds the chosen rate. The dimension cap causes no loss since LOCC cannot exceed $`\log_2\min(d_A,d_B)`$ ebits per input, by Schmidt rank on each pure branch and the resulting overlap bound with larger maximally entangled states. We can use a finite tree for the chosen block. Finite classical strings give countable alphabets, which may be truncated with arbitrarily small loss on a fixed state by retaining finitely many high-total-probability leaves and completing with an abort output. Finite-dimensional measurement compression is also available in the [bounded-width LOCC theorem](https://arxiv.org/abs/1904.10985). Twirling in dimension $`2^{k_0}`$ needs only finite randomness, e.g. by finite convex decomposition of the twirling channel.

Run $\lfloor n/s\rfloor$ copies in parallel with a fixed speaking schedule, padding with dummy stages and discarding unused inputs. This uses a constant number of messages, each of $`O(n)`$ bits, with constants allowed to depend on the chosen block. One-way hashing on the resulting independent Bell-diagonal blocks achieves every strictly smaller rate with vanishing error. In detail the Bell error labels have Shannon entropy $H$ per block. On $q$ blocks a typical set has at most $`2^{q(H+\epsilon)}`$ errors up to vanishing probability. Random bilateral Clifford syndrome extraction sacrificing $`\lceil q(H+2\epsilon)\rceil`$ pairs distinguishes the actual typical label from all competitors with failure tending to zero: each nonzero difference becomes a uniform nonzero Pauli label, so the probability of vanishing measured syndrome is at most $`2^{-\lceil q(H+2\epsilon)\rceil}`$. A union bound and averaging fix the Clifford. Alice sends the measured bits once, Bob decodes using his outcomes and corrects the retained pairs. This adds one linear-length message. Thus even the slow schedule and outcome caps eventually include the construction, proving pointwise convergence of $`B_n`$.

For uniformity, fix a tolerance. At each state choose the initial block with strict slack for that tolerance. By continuity of the **fixed block's** coherent information after twirling and continuity of $D$ ([Schmitt and Sutter, Theorem 1.2](https://arxiv.org/abs/2610.35722)), the same block works on a neighborhood with a common positive slack, or zero already suffices there. Hashing error estimates can be made uniform there. For a finite alphabet the variance of the information content is bounded uniformly by the alphabet size times $`\sup_{0<x\le1} x(\log_2 x)^2`$. Chebyshev therefore gives a uniform typical-set error. The decoder and Clifford may depend on the state being optimized. A finite subcover gives uniform convergence, without an effective bound on the selected initial blocks.

## 3. Why rational-input computability would supply a uniform cutoff

A computable cutoff suffices by Section 1. Conversely assume the requested rational-input algorithm. For trace distance at most $2^{-2\ell}$ with $`\ell=4(m+b+8)`$ the continuity theorem bounds the rate change by

$$
 4\cdot 2^{-\ell}(b+\ell+2)\le 2^{-m-4}.
$$

Use a finite rational net of that radius. One may round entries of a unit Frobenius norm square root to a complex dyadic grid of mesh $2^{-2\ell-2b-4}$ and normalize the product of the rounded matrix with its adjoint by its trace. The Frobenius error after vector normalization is at most twice the original rounding error and bounds the trace distance after partial trace. Include every nonzero grid matrix in the bounded entry box.

Obtain rational upper bounds $`u_i`$ within $2^{-m-4}$ at net centers $`\rho_i`$. Search increasing $N$ until, for each center, **all** states within that net ball satisfy

$$
 A_N(\rho)\ge u_i-2^{-m-1}.
$$

The test is semialgebraic, including the trace norm by an auxiliary positive square root. It terminates by uniform convergence and the two margins. The accepted $N$ works by continuity of $D$. This step avoids using an input continuity bound for an unknown limiting protocol.

## 4. One scalar upper-approximation question

Enumerate all dimension pairs $j\ge1$ and in each dimension all rational states $`\rho_{ji}`$, $i\ge1$, by effective enumeration. With the corresponding $`b_j`$, set

$$
 \mathcal M=\sum_{j,i\ge1}2^{-j-i}D(\rho_{ji})/b_j .
$$

This real is lower semicomputable by the finite optimizations. If $D$ is computable, geometric tails give computability of $\mathcal M$. Conversely an upper approximation to $\mathcal M$ bounds any individual summand from above by subtracting finite lower approximations to all the others. Search until the resulting interval after rescaling has the requested width. The tail and finite errors vanish, so this is a uniform algorithm. This observation isolates exactly the missing upper direction.

[Lami](https://arxiv.org/abs/2610.12454) discusses computability and the distinct PPT setting. We have no effective bound on $N$ or upper approximation for $\mathcal M$. The rate criterion eliminates an independent search over round growth and transcript budgets. It does not settle their combined convergence speed. Run `python3 check.py` for arithmetic checks on the explicit net margins.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
