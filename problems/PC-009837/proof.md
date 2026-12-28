# Conditional one-clean-qubit sampling from hard single-bit decisions

The alphabet has polynomial support, already in the certifiable regime. The quantitative change is min-entropy log₂ K + O(1) and the ability to turn one sampler into a predictor across a bundle. No distinct intermediate hardness class is claimed. The worst-case construction is nonconstructive and supplies no efficient sampling procedure for typical hard instances.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10733#issuecomment-8137640147) points to [Fujii et al.](https://arxiv.org/abs/1509.07276) on clean-qubit decision classes and [Morimae](https://arxiv.org/abs/1704.03640) on sampling hardness. Neither supplies the assumed efficiently generated hard distribution of single promise bits used here.

## Two precise conditional answers

Use the one-clean-qubit model of [Knill and Laflamme](https://arxiv.org/abs/quant-ph/9802037). Write $C_x$ for a uniform polynomial-size unitary circuit starting with one pure zero and all other qubits maximally mixed. A fixed output bit has probability $a_x$ of one, at least $2/3$ for a yes instance and at most $1/3$ for a no instance. Use the bounded-error **single-run** version of DQC1 throughout. Given any such promise problem we construct a random sampling experiment.

* Under the worst-case assumption that some such problem has no polynomial-size classical circuits (DQC1 outside P/poly in this convention), there is an ensemble on which every polynomial-time classical sampler has **negligible** probability of achieving TV $1/1000$ along an infinite subsequence of sizes. Assuming superpolynomial circuit lower bounds at all sufficiently large lengths gives this conclusion at all large sizes. This minimax distribution is nonconstructive. Efficient generation of it is not established.
* For an **efficiently generable** ensemble use the usual constant-error distributional hardness assumption explicitly. Some such problem has a polynomial-time samplable distribution on promised instances on which every polynomial-time randomized classifier errs with probability at least $1/5$ for infinitely many lengths. Then no polynomial-time classical sampler achieves that TV accuracy on even $9/10$ of the circuits at all large sizes. There is an all-large-length version with the corresponding assumption. This assumption concerns predicting a single decision, independent of the sampling and testing problem. I do not infer it from worst-case hardness.

The tests work for **all** instances without a computational assumption. The ensembles are deliberately structured. They do not target iid Haar gates or conventional IQP. Non-universality means a restricted device model without pure workspace, intermediate measurements, resets or universal post-processing. I make no unproved unconditional separation between decision classes.

## A circuit and its flatness

Take $K$ the next power of two at least the instance length $l$, and draw $K$ independent instances. A maximally mixed address $J$ coherently controls which $C_{x_j}$ runs on the same workspace. Extra mixed wires can be ignored. Multiplexing costs polynomial size, since a gate controlled on a logarithmic address can be synthesized by a unitary on $O(\log l)$ wires with polynomial overhead and no clean work qubits. Use exact circuit descriptions allowing these controlled elementary gates or synthesize to inverse-polynomial total norm error, which the strict margins below tolerate. A further maximally mixed bit controls swapping the output with another fresh maximally mixed bit, diluting the bias by one half. Measure only the address and the output bit $B$. No clean selector, postselection or verification witness is used.

In particular
$$
 p(j,1)=K^{-1}(1/4+a_{x_j}/2), \qquad p(j,0)=1/K-p(j,1).
$$
Every string in the output alphabet has probability in $[1/(4K),3/(4K)]$, and each conditional bias from $1/2$ has magnitude at least $1/12$. Every allowed input gives **full support**, and the min-entropy is $\log_2 K+O(1)$. Even the untrimmed $\ell_{2/3}$ quantity is $O(\sqrt K)$. Pad the workspace by $l$ mixed qubits if needed so the physical width and $l$ are polynomially related in both directions. The label indexes genuinely different decision trials, as opposed to appending independent padding to the output.

This device has one bit of purity in total. Its joint output before measurement has largest eigenvalue $2^{1-n}$ on $n$ qubits. Any $s$-wire reduction has operator norm at most $2^{1-s}$, precluding even preparation of two clean output wires. In particular this is not a pure-workspace universal processor hidden behind an NP search stage. The result is a sampling construction for this restricted ensemble.

## Test with no computational bound

Compute $p$ by direct simulation to TV at most $\epsilon/8$. For $N$ classical shots from an arbitrary $q$, the empirical law satisfies
$\mathbb E\|\hat q-q\|_{\rm TV}\le\frac12\sqrt{2K/N}$ by Cauchy–Schwarz. Include an extra bucket for malformed strings if necessary. With $N\ge 100(2K+1)/\epsilon^2$ the empirical error is at most $\epsilon/4$ except with probability at most $1/5$ by Markov. Accept within $\epsilon/2$ of the computed distribution. The two promised cases are separated. This explicitly uses independent shots and the permission for unbounded classical computation.

## From approximation to simultaneous predictions

Let a candidate classical sampler have law $q$ on an instance bundle. For each $j$ form $q(j,1)-q(j,0)$ and take its sign with fixed tie breaking. A wrong sign costs at least $1/(6K)$ in $\ell_1$ error on that pair. If TV is at most $1/1000$, at most $0.012K$ signs are wrong. By repeatedly sampling classically we can instead use empirical signs. With failure at most $e^{-l}$, an extra TV of at most $1/1000$ costs only polynomially many invocations, by coordinatewise Hoeffding with accuracy $1/(1000(2K+1))$ and a union bound. Thus a good bundle gives a vector of predictions with error fraction at most $0.024$ with overwhelming probability. Invalid outputs can first be mapped to one legal string.

For the efficient-distribution version insert the challenge at a uniformly random position among independent fillers. The position is independent of the completed iid bundle. Its predicted sign errs with probability at most $0.1+0.024+e^{-l}$ if the sampler succeeds on $9/10$ of bundles. This contradicts the stated assumption. No labels for fillers are needed.

## Worst-case version and amplification against rare successes

Here is why a nonuniform distribution and the stronger success bound follow from a worst-case separation. At infinitely many increasing lengths $l$, choose size bounds $s_l$ growing faster than any power of $l$ along those lengths such that no classifier of size $O(l(s_l+1))$ is correct on the whole promise. There is a distribution $\mu_l$ on promised inputs under which every size-$s_l$ circuit has error at least $1/3$. Otherwise finite minimax gives a mixture of such circuits correct with probability at least $2/3$ on every input. A majority of $O(l)$ draws then works simultaneously on all at most $2^l$ inputs by a union bound. Fixing the draws contradicts the size choice. Choose arbitrary distributions off these lengths. The same argument works at every sufficiently large length when the minimum size is superpolynomial in the eventual sense.

Suppose good bundles have probability at least $l^{-c}$ for some fixed $c>0$ on infinitely many selected lengths. Include the empirical prediction coins in the experiment. Let $R$ be the error fraction and
$$
 w=\exp[-A(R-0.03)_+],\qquad A=100(c+2)\log l .
$$
Then $Z=\mathbb E w\ge l^{-c}/2$ and the law $Q$ tilted by $w/Z$ has $\mathbb E_Q R\le 0.06+o(1)$, since $w\le l^{-3(c+2)}$ above $0.06$. The divergence of the tilted experiment from the original is at most $\log(1/Z)$. Because the inputs were independent, subadditivity of entropy gives
$$
 \sum_{j=1}^K D(Q_{X_j}\|\mu_l)\le\log(1/Z).
$$
Consequently, under the tilt the law of a uniformly chosen index and its input is within $\sqrt{\log(1/Z)/(2K)}=o(1)$ in TV of uniform index times $\mu_l$.

A classifier given $x$ draws a uniform slot, inserts $x$, fills the others from $\mu_l$, and obtains empirical predictions. It can use **advice** containing independent pre-drawn fillers and their correct labels. In computing $w$ it counts the hidden slot as correct. Call this weight $\tilde w$. Pointwise $w\le\tilde w\le e^{A/K}w$, so the corresponding tilted law differs by $o(1)$ in TV. In particular it still gives a near-original marginal on the index and hidden input, and error at most $0.06+o(1)$.

Keep the index and input fixed and repeat with fresh fillers and coins, accepting with probability $\tilde w$. This samples the conditional tilted distribution. To check truncation, put $h(j,x)=\mathbb E[\tilde w\mid j,X_j=x]$. Under the original marginal, the set $h<\mathbb E\tilde w/2$ has probability $o(1)$, since its mass under the tilted marginal is at most half its original mass. Elsewhere $O(l^{c+1})$ trials suffice with exponentially small timeout probability. Polynomial-bit implementations of the coin can make the sum of rounding errors negligible. The changed marginal, truncation and rounding therefore cost $o(1)$ total. Fix all randomness including filler advice by averaging. This gives a polynomial-size classifier of error below $1/3$, a contradiction. This also explains why merely citing a worst-case decision separation without dealing with the bundle distribution would not suffice.

The construction resolves the conditional existence question for a structured non-universal ensemble. It does not make the classical verifier polynomial-time or claim hardness of standard chaotic circuits. For that broader motivation see the [random sampling review](https://arxiv.org/abs/2206.04079).
