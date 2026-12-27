# A one-query obstruction to public-coin hardness for free energy

**PC-012687 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Results

Take the decision orientation in the question, with low free energy on YES instances. All reductions below are deterministic polynomial-time unless specified.

1. The general promise problem is in $\mathrm{SBQP}$, in addition to the known $\mathrm{qq\text{-}QAM}$ bound. The first containment still holds for a much larger oracle model below.
2. The real stoquastic restriction is $\mathrm{SBP}$-complete under many-one reductions. Hardness holds at $\beta=1$ and constant additive gap for two-body diagonal interactions with a **fixed nonzero transverse field on every site**. Terms satisfy the individual norm constraint. Polynomially many parallel interactions are used.
3. In a black-box model with membership access to two sets, there is a public-coin problem in $\mathrm{qq\text{-}QAM}$ decided by two parallel free-energy decisions, but impossible with one. Even the single decision may use a dense Hamiltonian specified by an oracle circuit for its matrix entries. The obstruction is the SBQP intersection lower bound of [Kretschmer, Theorem 12](https://arxiv.org/pdf/1902.02398), applied through a sign-sensitive thermal trace calculation.

Thus a many-one hardness proof for the original problem would put $\mathrm{qq\text{-}QAM}$ in $\mathrm{SBQP}$ and would need to evade this relativizing approach. This does not give an unconditional separation or address hardness under unrestricted Turing reductions.

## Thermal trace as a small probability

In SBP and SBQP a polynomial-time classical randomized or quantum test, respectively, has acceptance probability at least $2\theta$ on YES instances and at most $\theta$ on NO instances, for $\theta=2^{-p(\ell)}$ with $p$ polynomial and $\ell$ the input length. Use the promise versions throughout.

Suppose $\|H\|\le B$ for a positive polynomial integer $B$ (one can take $B=\max(1,m)$ in the question). Besides explicit local rational terms, allow any Hermitian matrix with real and imaginary parts computable as signed integers over a specified common denominator of polynomial bit length by a polynomial-time classical circuit with oracle queries. There is no sparsity assumption. A common denominator is available for the explicit rational inputs by taking the product over term entries. Rounding entries of explicit terms given to computable precision also works when their total operator-norm error is charged to the gap. Indeed the free energy is 1-Lipschitz in operator norm by eigenvalue perturbation.

Set $\delta=\min(1,\beta(b-a))$ and choose an integer
$$
t\ge\max\{1,2\beta B,8\beta^2 B^2/\delta\}
$$
by rounding up this maximum. Write $M=I-\beta H/t$, $Z_t=\operatorname{Tr}(M^t)$. For $|u|\le1/2$ the bounds $-u-u^2\le\log(1-u)\le-u$ follow by differentiation. Applying these on each eigenvalue yields
$$
e^{-\delta/8}Z\le Z_t\le Z.
$$
For $Z_*=e^{-\beta(a+b)/2}$, the ratio $Z_t/Z_*$ is therefore at least $e^{3\delta/8}$ on YES and at most $e^{-\delta/2}$ on NO. Trivial threshold cases can be answered first using $-B-n\log(2)/\beta\le F\le B$. For example if $b<-B-n/\beta$ return NO, and if $a>B$ return YES. If $a<-B-n/\beta$ return NO under the promise, and if $b>B$ return YES. The surviving thresholds are polynomially bounded.

Clear denominators in $M$ by an integer $D>0$. The integer $A=D^t Z_t$ is the sum over all closed basis paths $x_0,\ldots,x_{t-1},x_t=x_0$ of
$$
\operatorname{Re}\prod_{j=0}^{t-1}(DM)_{x_j x_{j+1}} .
$$
Each summand $v$ is computable exactly using polynomially many bits and operations. On a uniformly chosen path and an extra uniformly chosen $h$-bit integer $z$, output $s=\operatorname{sign}v$ if $z<|v|$ and zero otherwise. Here $h$ is a uniform polynomial bound with $|v|<2^h$. Thus $\mathbb E s=A/2^q$ for $q=nt+h$.

For a general Hamiltonian, use one extra uniform bit to replace zero by equiprobable signs, implement the resulting sign as a phase on the uniform superposition of all guesses, uncompute the work, then invert the uniform preparation. Observing all guesses zero has probability $(A/2^q)^2$. When $H$ is stoquastic, every entry of $M$ is nonnegative and the **same probability** is realized classically by requiring two independent guesses to yield $s=1$.

Accept only on success of all $r=\lceil 8/\delta\rceil$ independent tests. For
$$
T=(D^t Z_*/2^q)^{2r}
$$
this gives probability at least $e^6T$ on YES and at most $e^{-8}T$ on NO. The logarithm of $T$ has polynomial magnitude. To normalize, choose a length-dependent $\theta=2^{-p(\ell)}$ below a uniform lower bound on $T/4$. Multiply acceptance by a dyadic coin probability in $[\theta/T,2\theta/T]$. Such a coin is computable in polynomial time by ordinary fixed-precision evaluation with polynomially many bits (the multiplicative slack also avoids equality tests). This proves both upper bounds with a fixed threshold. The same construction works with direct deterministic oracle queries in the instance-generation step, with uniform bounds on all lengths and parameters. Quantum oracle calls in the phase calculation are coherent evaluations of the membership bits.

## Hardness with a fixed transverse field

A canonical SBP instance is a Boolean circuit with $K$ accepting inputs, promised $K\ge 2w$ or $K\le w$, for an integer $w\ge1$ in binary. Indeed a small-probability test is such a circuit after padding the random tape to have length at least $p(\ell)+1$. The number $w$ can then be the corresponding power of two.

Use AND and NOT gates and introduce a bit for every input and gate output. Enforce $z=xy$ by the nonnegative integer penalty
$$
xy-2xz-2yz+3z,
$$
and $z=1-x$ by $(z+x-1)^2$. Fix the final output to one by a linear penalty. Duplicate every bit and add its squared difference from its copy. All expressions are quadratic using $x^2=x$. The resulting diagonal cost $C$ has exactly $K$ zero strings and every other string costs at least one. Any two distinct zero strings have Hamming distance at least two. Write $N$ for the total number of bits.

Use the Hamiltonian
$$
H=L C-\sum_{i=1}^N X_i,\qquad L=1000(N+1)^2 .
$$
A bit is the projector onto value one. Integer coefficients, including constants, are implemented by repetitions of signed norm-one terms. This is a polynomial list of at most two-site operators. The field strength is one independent of $N$.

Let $P$ project onto the zero strings and $Q=I-P$. By duplication the field has zero $P,P$ block. For a unit vector with component norms $u=\|P\psi\|$ and $v=\|Q\psi\|$,
$$
\langle H\rangle\ge (L-N)v^2-2Nuv\ge -N^2/(L-N)>-0.01.
$$
Min-max on $P$ and $Q$ gives $K$ eigenvalues at most zero and the remaining eigenvalues at least $L-N$, with the empty-block convention when $K=0$. Hence at $\beta=1$
$$
K\le Z\le K e^{0.01}+2^N e^{-(L-N)}\le K e^{0.01}+0.01 .
$$
In particular $Z\ge2w$ on YES and $Z\le1.03w$ on NO. Take $a,b$ within $0.01$ of $-\log(1.8w)$ and $-\log(1.2w)$ respectively. This proves the claimed constant-gap many-one hardness. Dropping the field also proves diagonal hardness.

## Two calls versus one

Let $U=2^{2j}$ and $w=2^j$ with large $j$. Two unknown subsets of a universe of size $U$ are accessed by membership oracles. Each has size at most $w$ or at least $2w$. The input length parameter is $\log_2 U$. Accept exactly when both sets are large.

This task admits a classical public-coin proof. For one set use a random binary affine hash into $8w$ buckets and ask for a member hashing to zero. The nonempty-bucket probability is at most $1/8$ on small sets. For a large set the number of members hitting zero has mean $\mu\ge1/4$ and variance at most $\mu$ by pairwise independence, so the probability is at least $\mu/(1+\mu)\ge1/5$. Parallel independent hashes and a threshold strictly between $1/8$ and $1/5$ give error below $1/10$ for each set by concentration. Check both proffered answer lists. A qq-QAM verifier can generate the same public coins by measuring its EPR halves in the computational basis and measuring the returned answers classically. Soundness holds for any quantum strategy because a false witness for an empty bucket cannot pass.

Two parallel free-energy calls suffice in the entry-circuit model. For each set put zero on its members and one elsewhere on the diagonal of a Hamiltonian, with all other entries zero. At $\beta=10\log_2 U$ its partition function differs from the set size by at most $U e^{-\beta}<0.01$. Use the last threshold construction divided by $\beta$ and take the AND of the two replies.

Suppose instead that one deterministic polynomial-time oracle reduction could use a single promised free-energy decision, even allowing additional direct membership queries and arbitrary classical postprocessing. Run its direct queries along the all-zero transcript, branching over both putative free-energy replies. Fix all the membership locations encountered on these two branches to zero. Only $\operatorname{poly}(\log U)$ locations were used, so each set still has a free domain of size at least $U/2$. Restrict each to a fixed free subdomain of size $U/2$. Both answers to the original task remain possible, and all direct-query transcripts on these branches are fixed. Thus the output must be the thermal decision or its negation.

* In the first orientation the SBQP construction above decides the AND task with $\operatorname{poly}(\log U)$ membership queries. Kretschmer's bound is $\Omega(\min\{\sqrt w,\sqrt{(U/2)/w}\})$, a contradiction.
* In the reversed orientation the same construction decides its complement. Fix the other set to be large. Symmetrizing the acceptance probability divided by $\theta$ over first sets of size $s$ gives a polynomial $p(s)$ of degree $d$ at most twice the number of queries. Indeed each query raises amplitude degree by at most one, and a multilinear monomial on $h$ distinct membership variables averages to $(s)_h/(U/2)_h$ using falling factorials. We have $p(w)\ge2$ and $0\le p(s)\le1$ at all integers $2w\le s\le U/2$. Let $M_0=\max_{[w,U/2]}|p|\ge2$. Every point in this interval lies within $w$ of such an integer. Markov's polynomial derivative inequality therefore implies
$$
M_0\le 1+2w d^2 M_0/(U/2-w),
$$
forcing $d^2\ge (U/2-w)/(4w)$. This too exceeds a polylogarithmic query budget.

The oracle-circuit Hamiltonians used for the two-call upper bound need not be explicit local interactions. The point of this model is that even giving a one-call reduction this extra freedom fails. The original, unrelativized completeness question remains open.
