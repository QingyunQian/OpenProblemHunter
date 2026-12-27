# Producing a physical low-energy state by counting pairs of paths

**PC-013096 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope

There is a uniform quantum polynomial-time search-to-decision algorithm in the setting of the question for every real rational local Hamiltonian that is stoquastic in the supplied basis. It suffices that the **sum** have nonpositive off-diagonal entries. No frustration-freeness, uniqueness, lower bound on the excitation gap, or classical ground-state sampler is required.

More generally the same conclusion holds under the polynomial bound (1) below. This includes every real Hamiltonian that becomes stoquastic after conjugation by a diagonal sign matrix, **without knowing that matrix**, even if its signs do not have a supplied efficient description. The reduction uses only coherent NP queries, which it realizes by the given local-Hamiltonian decision oracle on promised instances.

## Filtering the energy

Let $B\ge1$ be a polynomial integer upper bound on $\|H\|$, obtained by summing elementary norm bounds on the terms. Put $\epsilon=\min(1,(b-a)/2)$, $G=2BI-H$ and $J_{xy}=|G_{xy}|$ entry by entry. Take an integer $L$ satisfying
$$
2^n \exp[-L\epsilon/(6B)]\le\epsilon/(8B).
$$
For example $L=\lceil (6B/\epsilon)(n+\lceil\log_2(8B/\epsilon)\rceil)\rceil$ suffices. Our more general assumption is that for this filter length we have a known polynomial bound $R\ge1$ with
$$
\frac{\|J^L\|_F}{\|G^L\|_F}\le R . \tag{1}
$$
Here $\|\cdot\|_F$ is the Frobenius norm. The ratio is one if $G=J$ or $G=SJS$ with $S$ diagonal in $\{\pm1\}$. The ratio measures cancellation across paths with common endpoints. It can grow too fast in general.

The ideal target is the normalized vectorized matrix
$$
|\Phi\rangle=\|G^L\|_F^{-1}\sum_{x,y}(G^L)_{xy}|x\rangle|y\rangle.
$$
Dropping the second register yields $G^{2L}/\operatorname{Tr}(G^{2L})$. In a ground eigenvector the eigenvalue of $G$ is $\lambda_0=2B-E_0(H)\in[B,3B]$, and $G$ is positive definite. For energies above $E_0+\epsilon/4$, each weight relative to $\lambda_0^{2L}$ is bounded by $(1-\epsilon/(12B))^{2L}$. Their total probability is at most $\epsilon/(8B)$. The ideal output energy is at most $E_0+\epsilon/4+2B\epsilon/(8B)=E_0+\epsilon/2$. Preparing the purification to trace distance $\xi=\epsilon/(8B)$ therefore suffices, by contractivity and the energy norm bound.

## Nonnegative counts from the local input

Clear denominators by a common positive integer $D$ of polynomial bit length, for example the product of the local entry denominators. Entries of $DG$ and $DJ$ are computable in polynomial time from two basis labels by summing the applicable local matrix entries.

For fixed $x,y$, let $C_+(x,y),C_-(x,y)$ count all length-$L$ paths from $x$ to $y$ with positive and negative product of entries of $DG$, respectively, **weighted by the absolute product**. These are ordinary $\#\mathrm P$ functions. Guess the intermediate labels, calculate the signed integer weight, then guess an integer below its absolute value using a fixed polynomial bit budget, rejecting guesses outside the interval. The entire product has polynomial bit length. Write $C=C_++C_-$ and $A=C_+-C_-$. Then
$$
C(x,y)=D^L(J^L)_{xy},\qquad A(x,y)=D^L(G^L)_{xy}.
$$
For each binary prefix $w$ of the $2n$ endpoint bits define
$$
W(w)=\sum_{xy\text{ extending }w} C(x,y)^2.
$$
This too is a $\#\mathrm P$ function. Guess endpoints once and use **two independent weighted paths with the same endpoints**. The squared amplitude weights are therefore accessible without an amplitude oracle or a lower bound on individual endpoint probabilities.

## From counts to a coherent state

Use Stockmeyer's approximate counting theorem with an NP oracle on the nonnegative counts above. For any inverse-polynomial $\tau>0$ one gets estimates with relative error at most $\tau$, in randomized polynomial time, with failure reduced by repetition to $2^{-2n-12}$ per argument. Detect zeros exactly by an NP query. Fix the random tapes once across all arguments of each type. By a union bound over the prefixes and the endpoint pairs, with probability greater than $0.99$ **all** estimates are good. No enumeration is used to choose these tapes. Condition on that event. The fixed-tape computations are deterministic and can be run reversibly on superpositions, computing and uncomputing their work after a controlled rotation.

First prepare
$$
|c\rangle=\frac{\sum C(x,y)|x,y\rangle}{(\sum C(x,y)^2)^{1/2}}
$$
approximately. Following the prefix tree, rotate each fresh bit with amplitudes proportional to the square roots of the two estimated child counts $W(w0),W(w1)$. For $\tau\le1/8$, each nonzero conditional amplitude has ratio to its true value between $\sqrt{(1-\tau)/(1+\tau)}$ and its reciprocal, hence differs relatively by at most $3\tau$. Zero children remain zero. Zero parents can use an arbitrary fixed rotation. The vector error is at most $6n\tau$ by telescoping the $2n$ updates against the ideal prefixes.

For each endpoint pair with $C>0$, compute the ratio
$$
\widehat r=\frac{\widehat C_+-\widehat C_-}{\widehat C_++\widehat C_-}.
$$
It lies in $[-1,1]$ and differs from $A/C$ by at most $2\tau/(1-\tau)\le3\tau$, even if the signed difference is tiny. Put zero on zero denominators. Rotate a flag with signed success amplitude $\widehat r$, uncompute the estimates and measure the flag. Ideally the unnormalized success vector is $\sum A(x,y)|x,y\rangle/\sqrt{\sum C(x,y)^2}$, of norm at least $1/R$. Its normalized direction is $|\Phi\rangle$. We only require accuracy of the success branch and make no linear error assumption about the complementary square-root amplitude.

Choose $\tau=\xi/[100R(n+1)]$. The unnormalized success-vector error is at most $(6n+3)\tau$ plus numerical compilation error, which we take at most $\xi/(10R)$. This is below $\xi/(2R)$. In particular each trial succeeds with probability at least $1/(4R^2)$, and the normalized vector error is at most $\xi$ by the triangle inequality and normalization. Arithmetic and controlled rotations can be compiled to these tolerances in polynomial size. The counts have polynomial bit length, zero cases are handled separately and bounded real rotation amplitudes can be converted to angles with polynomially many precision bits even at the endpoints. In the stoquastic case one may omit the flag entirely.

Repeat with fresh registers for $\lceil 20R^2\rceil$ trials or until the first success, with any fallback state on total failure. Together with the common-tape event this gives success probability above $2/3$. Discard the second endpoint register on success. The physical first register has energy at most $E_0+3\epsilon/4\le(a+b)/2$ on YES instances. If a pure output is desired, reduce $\epsilon$ by a further constant factor and measure the second register instead. Conditional excess energy above $E_0$ is nonnegative, so Markov's inequality bounds the probability of excess above $(b-a)/2$ by $3/40$ when using $\epsilon/10$ in the algorithm, with (1) then required for the longer filter.

## Decision oracle and limitation

Every NP query can be reduced by a uniform deterministic classical many-one reduction to the fixed QMA-complete local-Hamiltonian promise problem. Both truth values of the NP predicate give promised queries. Compute the reduction reversibly, query the given Boolean oracle and uncompute. This implementation works for any fixed behavior off promise. The polynomial cost includes dependence on $B,1/\epsilon,R$. The proof gives no polynomial upper bound on (1) for a general signed Hamiltonian and does not solve unrestricted QMA search.

### Counting details

For completeness, the counting subroutine can use the following version of Stockmeyer's method. Given a nonempty set of $N$ accepted strings of length $q$, count a Cartesian power with $s=\lceil 16/\tau\rceil$ factors. For every $0\le j\le qs+3$ test by NP whether a random binary affine hash into $j$ bits hits zero on this power. The number of hits has mean $\mu=N^s2^{-j}$ and variance at most $\mu$ by pairwise independence. The probability of a nonempty bucket is at most $1/4$ if $\mu\le1/4$, and at least $4/5$ if $\mu\ge4$ by Cauchy–Schwarz. Independent repetitions with majority suffice to make all such decisive tests correct except with the stated per-argument failure probability. Take the largest $j$ voted nonempty, which exists since $j=0$ always works. Then $s\log_2 N-3\le j\le s\log_2 N+2$. Even allowing for rounding $2^{j/s}$ to relative accuracy $\tau/4$, the estimate has relative error below $\tau$. This also verifies that only ordinary polynomial witness predicates are queried.
