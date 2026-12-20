# A uniform eleven-copy CHSH bound

Qingyun Qian and Huai-Ming Yu

Write $v=(1+u)/2$, $0\le u\le1$. For every local wiring of at most eleven isotropic boxes the standard CHSH value is at most $4v$. This includes the whole open interval in PC-8718. We use [Forster's splitting relaxation](https://arxiv.org/abs/1105.1357) with a different treatment of visibility. The decisive point is to compare coefficients in a nonnegative polynomial basis before evaluating at a visibility. No discretization or floating-point tolerance enters.

## 1. Splitting a fixed deterministic wiring

Condition on all local and shared random seeds. Fill unused boxes with dummy queries after the answer is fixed. For each local setting the string of outputs indexed by the $n$ boxes is uniform by independence of resources and no-signalling, even with a history-dependent permutation. Denote the counts of transcripts giving final sign $+1$ by $p,q$ on the two sides. The counts depend only on the respective settings. Fix one setting pair for now.

Take the first box queried by Alice. Her input to it is fixed. Bob may reach it after other queries. For this box relabel Bob's bit by XOR with the product of his input and the fixed Alice input. This is a bijection of Bob's transcripts for the fixed setting pair. The relabeling is used in the analysis of this single correlator only. Conditional on fixing the first Alice bit and this relabeled Bob bit, one may simulate both local strategies on the remaining boxes. At Bob's query to the removed box, reconstruct his raw bit using his then available input and the fixed relabeled bit.

Indeed a transcript probability is the product of box probabilities at its prescribed inputs. The removed factor is $(3+u)/8$ for equal fixed bits and $(1-u)/8$ for unequal fixed bits, independent of the rest. The remaining factors are exactly those of the simulated wiring. This factorization avoids conditioning on an impossible event at the endpoint. For each fixed Alice bit, her transcript count is independent of the relabeled Bob bit, and conversely. Thus the counts split as $p=a+b$ and $q=c+d$, with each part between zero and $2^{n-1}$. Allowing different optimal subwirings for all four terms can only increase an upper bound.

## 2. A coefficient envelope

Represent a correlation times $8^n$ in the basis $u^i(1-u)^{n-i}$, omitting binomial factors. Define $H_n(p,q)_i$ to upper-bound each coefficient separately. Initially $H_0(p,q)_0=1$ for $p=q$ and $-1$ otherwise. Write $H=H_{n-1}$ and set
$$
A_i=H(a,c)_i+H(b,d)_i,\qquad
B_i=H(a,d)_i+H(b,c)_i
$$
with indices outside the old range zero. Use
$$
H_n(p,q)_i=\max_{a+b=p,\ c+d=q}\left(3 A_i+B_i+4 A_{i-1}\right).
$$
This follows from $3+u=3(1-u)+4u$. Every multiplier is nonnegative. Induction applies even to negative coefficients and even if the maximizing splits have no simultaneous physical realization. Interchanging the parties and simultaneously complementing their counts leave the envelope invariant, by induction. Exchanging both halves of both splits leaves the score invariant as well.

## 3. Four settings and the comparison

Put $M=2^n$ and write $h(p,q)=H_n(p,q)_i$ at one fixed coefficient. The minus sign in CHSH can be absorbed by flipping Bob's final output on that one correlator when taking its upper bound. Thus maximize
$$
h(p,r)+h(p,s)+h(q,r)+h(q,M-s).
$$
First fix $p,q$, then maximize independently over $r$ and $s$. The maximum must be compared with
$$
8^n\left(2\binom{n-1}{i}+4\binom{n-1}{i-1}\right),
$$
since $4v=2(1-u)+4u$. Out-of-range binomials vanish. The maximum over coefficients of the difference is exactly zero at each $n=1,\ldots,11$, by the finite calculation below. Nonnegativity of the basis implies the claimed pointwise upper bound. Any convex mixture of these strategies obeys it, and using one box gives equality.

## 4. Reproducibility

[bell.cpp](bell.cpp) implements the recursion. It uses representatives $p\le M/2$, $p\le r\le M-p$ and enumerates the smaller first half $a\le p/2$, allowing both orders on Bob's side. The four reflected table entries of one representative belong to no other representative. Only that thread writes them. The comparison runs over all counts, without symmetry restrictions. Each table coefficient has absolute value at most $8^n\binom ni$ by the recurrence and Pascal's identity. Even the four-term sums and differences fit in signed 64 bits at $n=11$. The initialization sentinel is replaced by a valid split before any value is reused.

[verify.py](verify.py) checks all eleven maxima, then repeats the first four sizes using arbitrary-precision integers, all ordered splits and an unseparated four-count maximum. See [recorded output](check_output.txt). The finite conclusion is uniform in visibility. An all-copy proof would require an argument beyond the checked levels.
