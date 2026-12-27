# Completeness amplification from a smoothed likelihood ratio of the witness

**PC-009865 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A distributional condition with no access assumption

Let $G$ be the acceptance effect on the $w$ witness qubits of an ordinary StoqMA verifier. Denote its thresholds by $1/2\le b<a\le1$, with $\Delta=a-b$ inverse polynomial. Use rational thresholds, shrinking the gap by a constant factor first if their representation requires approximation. Fix a known polynomially bounded integer $K\ge 1$ and put
$$
d=w+1+\lceil\log_2(K/\Delta)\rceil,\qquad
T=\lceil32d/\Delta\rceil .
$$

**Theorem.** It suffices that on each YES input there is a real nonnegative unit eigenvector $v$ of $G$ of eigenvalue $\lambda\ge a$ such that, writing $B=\sum_x v_x$,
$$
\sum_{x:\ Bv_x>K}v_x^2\le\frac{1}{4(T+1)}. \tag{1}
$$
Then the problem has an MA protocol. In particular it admits a verifier in the original StoqMA gate model with negligible completeness error and soundness at most $1/2+\operatorname{negl}(n)$.

The condition compares the Born probabilities $p_x=v_x^2$ with the law $\mu_x=v_x/B$. The likelihood ratio $p_x/\mu_x=Bv_x$ need only be bounded outside a small exceptional set under $p$. The verifier gets no description of either law, of the support, of a guiding function, or of the exceptional set. It uses a single basis label and an upward estimate of the eigenvalue as classical advice from Merlin. The protocol allows constant completeness bounded away from one in the original verifier.

In particular a witness flat on any unknown set satisfies (1) with $K=1$. More generally, a polynomial bound on $B\sum_x v_x^3$ suffices by Markov's inequality and a suitably larger polynomial $K$, since $T$ depends on $K$ only logarithmically. In Rényi entropy language the latter sufficient condition is
$$
H_{1/2}(p)-H_{3/2}(p)=O(\log n)
$$
for input length $n$, directly by the definition of the entropies. Smoothing in (1) genuinely changes the admissible amplitude profiles. For example take $2^{5m}$ entries of weight one, one of weight $2^{2m}$ and the rest zero in dimension $2^{6m}$, then normalize in Euclidean norm. The exceptional Born mass is below $2^{-m}$ at $K=1$, whereas $B\sum v_x^3\ge 2^{m}/4$. This compares the two vector criteria without making a circuit realization assumption.

## 1. Sampling a row without enumerating it

Write $J$ for the isometry appending the verifier's prescribed input, zeros and plus states and $U$ for its permutation. Then
$$
G=\tfrac12(I+J^\dagger U^{-1}X_{\rm out} UJ).
$$
The second term inside the parentheses is symmetric, entrywise nonnegative and substochastic. Indeed from basis label $x$, fill the plus ancillas by fair random bits, apply the permutation, flip the output bit and undo the permutation. If the fixed input or zero bits were changed, return a cemetery symbol. Otherwise return the resulting witness label. The probability of each transition equals the corresponding compressed matrix element, since the initial and final plus-state factors multiply to the reciprocal of the number of coin strings. Mix this procedure equally with staying put to obtain a row sample of $G$. This also proves that $G$ is symmetric, positive semidefinite and substochastic with norm at most one. In particular a nonnegative maximizing eigenvector always exists. The additional hypothesis is (1).

## 2. The test

Merlin sends $x_0$ and a dyadic $r\in[a,1]$ with $\lceil\log_2(16T)\rceil$ fractional bits. Start with one particle at $x_0$. Each particle at $x$ has two independent opportunities to produce children. On each opportunity, with probability $1/(2r)$ attempt a row step of $G$ at $x$. A non-cemetery result creates one child at that label. Parents are then removed. Reject if the population ever exceeds
$$
C=16(T+1)^2 K.
$$
Accept on survival to step $T$. Initially analyze exact coins. Write $L=G/r$ for the mean offspring matrix and omit the population cutoff when upper bounding acceptance.

In NO, the expected population at time $T$ is bounded by
$$
(L^T\mathbf 1)_{x_0}
\le 2^{w/2}(b/r)^T\le 2^{w/2}e^{-\Delta T}
\le\frac{1}{64(T+1)K}.
\tag{2}
$$
Here the superscript $T$ denotes a power. The last inequality uses $T+1\le34d/\Delta$, $K/\Delta\le 2^{d-1}$ and $w\le d$. Markov's inequality bounds the survival probability by the same expression, uniformly in both messages.

## 3. Completeness with a hidden deletion rule

On YES choose $r$ by rounding $\lambda$ upward, so $\alpha=\lambda/r\in[1-1/(8T),1]$. For analysis only, randomize the initial label according to $\mu$. Since $\mu L=\alpha\mu$, the expected label counts at time $t$ are $\alpha^t\mu$ and the expected total population is at most one. Thus the probability of exceeding the cap at any time is at most
$$
(T+1)/C=1/[16(T+1)K]. \tag{3}
$$

Call labels with $Bv_x>K$ exceptional. Couple the original process to a smaller one in which a lineage is deleted as soon as it touches an exceptional label, even at time zero. This deletion is a **proof device**. It is never performed by Arthur. For the smaller process let $W_t$ be the sum of $v_x$ over all live particles at time $t$.

For the undeleted process the expected final weight is $\alpha^T/B$. The expected contribution of lineages passing through the exceptional set at a specified time $s$ is exactly
$$
\sum_{x\ \mathrm{exceptional}}
\alpha^s\mu_x(L^{T-s}v)_x
=\frac{\alpha^T}{B}\sum_{x\ \mathrm{exceptional}}v_x^2 .
$$
The union bound with (1) gives
$$
\mathbb E W_T\ge\frac{3\alpha^T}{4B}\ge\frac1{2B}.
\tag{4}
$$

For the second moment, condition on the entire live population. The next total weight is a sum of independent child weights in $[0,K/B]$. Its conditional mean is at most $\alpha W_t$, by positivity and $Lv=\alpha v$. Its conditional variance is at most $(K/B)\alpha W_t$, since $z^2\le(K/B)z$ for each possible child weight. Consequently
$$
\mathbb E W_{t+1}^2\le \mathbb E W_t^2+(K/B)\mathbb E W_t.
$$
The mean is at most $1/B$ throughout and $\mathbb E W_0^2\le K/B^2$. Hence $\mathbb E W_T^2\le (T+1)K/B^2$. Cauchy–Schwarz and (4) show that the smaller process has positive weight with probability at least $1/[4(T+1)K]$. In that event the original untruncated population survives. Subtracting (3), the actual test accepts with probability at least
$$
3/[16(T+1)K]
$$
averaged over the initial label. At least one fixed $x_0$ attains this probability. This is why Merlin need only specify one seed, however difficult sampling $\mu$ might be.

## 4. Amplification and the exact gate restriction

To implement bounded-time coins, round $1/(2r)$ to a dyadic with error at most $1/[256CT(T+1)K]$. A coupling over at most $2CT$ attempts changes the acceptance probability by at most $1/[128(T+1)K]$. Stop building an oversized population immediately. The resulting inverse-polynomial gap about the threshold $1/[10(T+1)K]$ suffices for polynomially many independent classical repetitions on the **same** $(x_0,r)$. Hoeffding's inequality gives error below $2^{-n}$ in both cases by using, for instance, $1000(n+1)(T+1)^2K^2$ repetitions. Reject malformed messages.

Finally compute this classical decision reversibly on the witness bits and on fresh plus-state random bits, retaining the bits and workspace. With an output initially in $|+\rangle$ and an extra zero bit, swap these two bits on rejection. Measuring only the output in the Hadamard basis gives acceptance probability $1/2$ plus half the classical acceptance probability on basis witnesses. On a superposition the retained witness and coins make the result a convex mixture. This yields the claimed restricted verifier.

Conversely, any MA protocol has such a diagonal StoqMA verifier with a basis eigenvector attaining its maximum, by the same final construction. Thus **MA equals the subclass admitting verifiers satisfying (1)**, with polynomial $K$ allowed to depend on the verifier family. The argument also works with reversible classical oracle gates. In particular the known oracle separation implies that in that oracle world a separating language cannot have any such verifier family.

The proof uses a branching population as in projection Monte Carlo. The new criterion controls the contribution of hidden high-amplitude lineages under the stationary weighted law. It leaves open general StoqMA, where that contribution can be too large. For instance, a tensor power of a fixed biased positive qubit amplitude pair has typical $\log(Bv_x)$ growing linearly under $p$, by the law of large numbers and strict positivity of the one-site relative entropy between $p$ and $\mu$. Such a vector can be easy to describe while failing (1).
