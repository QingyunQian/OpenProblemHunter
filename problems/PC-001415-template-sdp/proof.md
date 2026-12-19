# Partial Result: Two-template fidelity SDP reducing to Forrelation (PC-1415)

**Scope and status (Partial Result).** This submission is a **partial result**, not a full solution to PC-1415. Two explicit clarifications govern its interpretation:
1. **Direct corollary of Forrelation (`arXiv:1411.5729`).** For rank-one templates $P = |u\rangle\langle u|$ and $Q = |v\rangle\langle v|$, the SDP optimum $\max\{t : X \succeq 0, \operatorname{tr} X = 1, \operatorname{tr}(PX), \operatorname{tr}(QX) \ge t\}$ admits the elementary closed form $(1 + |z|)/2$, where $z = \langle u, v\rangle$. On the oracle family below, $z$ is literally the two-fold **Forrelation** quantity of **Aaronson and Ambainis** (`arXiv:1411.5729`). Thus the exponential query separation is a **direct corollary of their theorem**: neither the explicit Gibbs-state preparation nor the SDP structure contributes to the speedup.
2. **Input-model mismatch with standard SDP-solver literature & no practical-motivation claim.** The $\Omega(\sqrt{N}/\log N)$ classical lower bound holds because the classical solver is given indexed query access to the sign arrays $(f, g)$ rather than direct entries of the SDP input matrices ($P, Q$; forming entries of $v = H^{\otimes n} g/\sqrt{N}$ requires a Hadamard transform of $g$). This contrasts with the standard **entry/sparse-access** and **quantum-state/block-encoding** input models used in quantum SDP-solver literature (where both input matrices or purified state copies are provided directly). We do **not** claim that this synthetic two-template Forrelation promise family is practically motivated.

## Explicit Gibbs-state solver (for completeness)

For $c=|\langle u,v\rangle|$, the equal-weight mixture $M=(P+Q)/2$ has largest eigenvalue $(1+c)/2$ by diagonalizing the two-template Gram matrix. This upper bounds the minimum pass probability. It is attained by the phase-aligned sum, also when $c=0$. In fact the thermal approximation $\rho=\exp(\beta M)/Z$ has equal pass probabilities by the unitary exchanging the aligned vectors. Thus it incurs loss at most $\log N/\beta$ by the entropy bound on log-sum-exp. There is no iterative dual search: symmetry fixes the weights. Choose $\beta=4\log N/\epsilon$, $0<\epsilon<1/4$.

Here is an explicit preparation for real templates given by controlled preparation circuits and their inverses, including the nearly dependent case. Put $z=\langle u,v\rangle$ **signed**. Prepare a coherent choice of the two states and Hadamard the label. The outcomes $\pm$ occur with probabilities $p_\pm=(1\pm z)/2$ and give the normalized sum and difference when nonzero. Their eigenvalues under $M$ are $p_\pm$. The required mixture has the following unnormalized classical weights:
$$N\text{ on }I/N,\quad e^{\beta p_+}-1\text{ on the sum},\quad e^{\beta p_-}-1\text{ on the difference}.$$
This positive background avoids having to prepare the orthogonal complement.

Estimate the Bernoulli parameter $p_+$ within $\delta=\epsilon/(256\beta)$ by $O(\delta^{-2}\log(1/\alpha))$ calls with failure at most $\alpha/2$ and set the other estimate by complement. Drop any branch with estimate below $2\delta$. Its true weight is at most $e^{3\beta\delta}-1$. For retained branches approximate weights using the estimates. In units of the true normalizer, the sum of all absolute weight changes is at most
$$2(e^{3\beta\delta}-1)+(e^{\beta\delta}-1)(e^{\beta p_+}+e^{\beta p_-})/Z<\epsilon/16,$$
since $N\ge2$. Normalizing gives TV at most this quantity. Each retained projection succeeds with probability at least $\delta$. After $\lceil\log(32/\epsilon)/\delta\rceil$ failures substitute a fixed state. With another $\epsilon/32$ budget for classical probability rounding the trace distance is below $\epsilon/8$. The exponentials can be evaluated after subtracting the largest log weight, with polynomial precision cost in $\log N,1/\epsilon$ (Taylor with range reduction suffices).

Measure a random one of the two tests by inverse preparation and a zero check on fresh outputs. Hoeffding with $O(\epsilon^{-2}\log(1/\alpha))$ trials estimates their mean to $\epsilon/4$ except with probability $\alpha/2$. Thus total additive error is below $\epsilon$ with confidence $1-\alpha$. State preparation, training statistics, classical weights and output are all polynomial in $\log N,1/\epsilon,\log(1/\alpha)$ when preparation circuits have such cost. *(Note: simply estimating the scalar overlap $z = \langle u,v\rangle$ and returning $(1+|z|)/2$ is strictly cheaper than preparing the Gibbs state; the Gibbs construction is included only as an explicit primal witness, not as the source of the query speedup.)*

## Oracle instance and comparison of input models

Let $N=2^n$, supply sign arrays $f,g \in \{\pm 1\}^N$ through ordinary indexed value oracles, and define $u=f/\sqrt N,\ v=H^{\otimes n}g/\sqrt N$. The quantum algorithm queries these same arrays coherently via phase kickback and $O(n)$ gates per preparation. The overlap $z = \langle u, v\rangle$ is literally two-fold Forrelation. Under the Aaronson–Ambainis promise $|z|\le 0.01$ versus $z\ge 0.6$, the SDP optima are at most $0.505$ versus at least $0.8$. Even $\epsilon=0.1$ at constant confidence above $2/3$ distinguishes them, so the Aaronson–Ambainis randomized query lower bound $\Omega(\sqrt N/\log N)$ applies directly to every classical value-query algorithm receiving $(f, g)$.

By contrast, in standard SDP-solver input models: (i) under **matrix-entry / sparse access** to $P$ and $Q$, the entry $Q_{ij} = v_i v_j$ already contains the Hadamard-transformed vector $v$; (ii) under **quantum-state input** copies of $|u\rangle, |v\rangle$, both quantum and SWAP-test/amplitude-estimation routines access the states directly. If coherent loading requires reading $N$ fresh entries, the polylogarithmic query bound no longer applies; providing precomputed $v$ entries changes the classical problem.

## References

- S. Aaronson and A. Ambainis, *Forrelation: A problem that optimally separates quantum from classical computing*, [arXiv:1411.5729](https://arxiv.org/abs/1411.5729).

## Check

Numerically check the Gibbs mixture identity in the eigenbasis, including vanishing weight, negative overlap, and the entropy margin at dimensions $N = 2, 8, 64$.
