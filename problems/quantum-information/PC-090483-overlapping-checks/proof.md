# Which small stabilizer spaces can move the hashing transition?

Qingyun Qian

**Theorem.** For independent qubit depolarizing noise of total error probability $0\le p\le p_b$, every nonzero stabilizer space of binary dimension at most three has strictly negative hashing gain. Here $p_b=3(1-\lambda)/4\simeq0.1838417503$, where $\lambda^3+\lambda^2=1$ and $0<\lambda<1$. Neither block length nor overlap is restricted. This is the sharp boundary for the existence of a positive gain among blocks with one to three independent checks, because a single check suffices above it in the positive-hashing regime.

There are also two unrestricted-rank criteria, in [the forest proof](forest.md) and [the moment proof](moments.md). The statements concern normalized stabilizer projectors. The transition for arbitrary qLDPC codes remains open.

## From finite gains to the original question

Work in the binary Pauli space, with phases suppressed. Take $S$ of rank $r>0$, the error $E$ with independent law $(1-p,p/3,p/3,p/3)$ at each coordinate, and the syndrome $Y$. Use natural logarithms. Define

$$
K_p(S)=H(E\mid E+S),\quad D_p(S)=r\ln 2-H(Y),\quad g_p(S)=K_p(S)-D_p(S).
$$

Here $E+S$ denotes the coset. For a stabilizer on $n$ physical qubits, coherent information in nats equals $n(\ln 2-H(P_p))+g_p(S)$, by [#4330, Section 1](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md). In the positive-hashing range, that submission identifies the transition as the infimum of noise levels admitting a finite positive gain. Thus a witness improving the upper endpoint needs at least four independent checks in one support-connected factor. The positive side for $p_b<p<p_h$ follows from the one-check construction of [Khodaiemehr and Feng](https://arxiv.org/abs/2612.27233) and [arXiv:2612.25093, Theorem 2](https://arxiv.org/abs/2612.25093). Here $p_h$ is the first zero of $\ln 2-H(P_p)$.

A rate consequence holds for a class of families. Suppose there is a basis of check weight at most a fixed $w$ whose support-connected components each either have at most three vertices or satisfy the forest hypotheses below. In a component of rank at most three there are at most $3w$ active sites, giving finitely many possibilities up to relabeling. The minimum of $(D-K)/r$ over these types at $p_b$ is positive. The forest estimate gives at least $10^{-3}\beta^w$ per independent check, with $\beta=\lambda^2$. Add over disjoint supports. For some $0<\eta<\ln 2$, $g_p\le-\eta r$ uniformly. Data processing through any recovery of entanglement fidelity tending to one and continuity of conditional entropy give

$$
\limsup k/n \le 1-H(P_p)/(\ln 2-\eta)<1-H(P_p)/\ln 2\qquad(0<p\le p_b).
$$

The root calculation, monotonicity of $K,D$ and the one-direction walk comparison are given in [forest.md](forest.md). In particular $K_p$ increases and $D_p$ decreases with noise up to $3/4$. A single direction of weight $w$ has ambiguity $K_p(w)$ and deficit $f(\lambda_p^w)$, with $\lambda_p=1-4p/3$ and

$$
 f(x)=((1+x)\ln(1+x)+(1-x)\ln(1-x))/2 \ge x^2/2.
$$

## One and two generators

The rank-two argument works even for a binary plane without commutation, interpreting the syndrome simply as the two symplectic evaluations. Put $p_+=183842/10^6$. The [rational check](verify_rank_two.py) proves $0.183841<p_b<p_+$, $\lambda<0.755$ and $\beta<0.570$. It proves the following one-direction inequalities:

- For $1\le w\le5$, $f(\lambda_{p_+}^w)-K_{p_+}(w)>0.007$.
- For $w\ge6$, $K_{p_b}(w)<0.358\beta^w$. Indeed $K_{p_+}(6)/\lambda_{p_+}^{12}<0.358$ and at $p_b$ the walk coefficient of every power $w\ge6$ is at most the sixth coefficient by [Corollary IV.7](https://arxiv.org/pdf/2612.27233#page=8).

These prove the rank-one case. The second bound is at the true crossing. We use $p_+$ only for finite comparisons.

Order the three nonzero plane weights as $i\le j\le k$. Let $x=\lambda^i,y=\lambda^j,z=\lambda^k$. The likelihood product inequality and the conditional syndrome estimate of [rank_three.md, Endpoint and increments](rank_three.md) give

$$
 K_{p_b}(S)\le K_{p_b}(i)+K_{p_b}(j)+K_{p_b}(k),\qquad
 D_{p_b}(S)\ge f(x)+(y^2+z^2)/(2(1+x)).
$$

If $i\ge6$, every squared bias has coefficient greater than $0.406$ in this lower bound. If $i\le5$ and $j\ge6$, the single-direction margin is greater than $0.007$, and the combined possible loss on the other two directions is bounded by $2(0.358-0.284)(0.570)^6<0.007$. This leaves $i\le j\le5$ and $j\le k\le i+j$.

At an active site, the restriction map of the plane has rank one or two. In the first case exactly one direction vanishes there, in the second all three nonzero Pauli labels occur. Let $t$ count the second kind. Then the number of active sites is $N=(i+j+k-t)/2$, and the multiplicities of the three kinds of rank-one sites are $N-i,N-j,N-k$. Every nonnegative integral possibility occurs in the loop $0\le t\le i$ up to site and Pauli permutations. Commutation amounts to even $t$. The site symmetry used here is exact for depolarizing noise.

For the 50 weight triples, the verifier evaluates $D_{p_+}$ by Walsh inversion and first uses the sum of single-direction ambiguities. For 14 triples this is inconclusive, so it evaluates the full plane ambiguity on all such site profiles. In total there are 74 profiles, 44 commuting. The minimum certified margin among the finite comparisons exceeds $0.0013$ nats. These constants are for the finite range only. The [full rank-three argument](rank_three.md) next uses the rank-two conclusion and a tighter bound on a few small planes.

## Exact finite arithmetic

For each nonzero direction $s$, the likelihood ratio on error $e$ is $(p/(3(1-p)))^{w(e+s)-w(e)}$. The verifier convolves these integer exponent vectors over sites, with rational masses. Ambiguity is the expectation of the logarithm of one plus the sum of those ratios. For syndrome density $v=2^r\Pr(Y=y)$, the deficit is the uniform average of $v\ln v$. The Fourier coefficients of that density are $\lambda_p^{w(s)}$ since the sites are independent.

The rank-two script extracts a power of two and bounds the logarithm of the mantissa $x\in[1,2]$ by 18 terms of the odd-power series at $t=(x-1)/(x+1)$, with positive remainder at most $2t^{37}/(37(1-t^2))$. All operations use rational numbers. The rank-three script uses a separate outward-rounded fixed-point implementation. The checks certify finite inequalities within analytic arguments, without floating-point threshold decisions.
