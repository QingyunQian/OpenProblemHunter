# Exactly which preparations force complete positivity?

In the [operational test](proof.md) the calibrated product actions, linearity and preparation consistency identify the joint rule on any admissible input $`\rho`$ with $`(\Phi\otimes{\rm id})(\rho)`$. Here I ask when physical admissibility of the resulting outputs logically forces CP for **all** initially positive trace-preserving path maps. This question differs from process tomography. Reconstructing a map permits a separate mathematical check of its Choi matrix even if positivity on the test inputs does not imply CP.

Use $`d=4`$, with $`R`$ also four-dimensional. Include the product tests in the preparation set $`\mathcal S`$. Put $`r=\operatorname{Tr}_A\rho`$ and define

```math
f(\rho)=\frac1d\lambda_{\max}\left[(I\otimes r^{-1/2})\,\rho\,(I\otimes r^{-1/2})\right],
 \qquad f_*=\sup_{\rho\in\mathcal S} f(\rho).
```

Use the inverse on the support, zero otherwise. Positivity gives $`\operatorname{supp}\rho\subseteq A\otimes\operatorname{supp}r`$. The quantity inside the maximum eigenvalue has trace $`\operatorname{rank}r`$, so $`f(\rho)\le\operatorname{rank}r/d\le1`$. Pure product tests give $`f_*\ge1/d`$.

## Exact criterion

**The implication holds if and only if $`f_*=1`$.** For a finite list and all its classical mixtures, this requires and suffices that the list contain a pure input of full Schmidt rank across paths and reference. It need not be maximally entangled. Many individually entangled mixed probes do not in general replace it.

To see the operational meaning, let $`M`$ be a filter on $`R`$ with nonzero success probability. For $`w=(I\otimes M^\dagger)|\Omega\rangle`$ the overlap of the filtered, normalized state with $`\Omega`$ is

```math
\frac{\langle w|\rho|w\rangle}{d\langle w|I\otimes r|w\rangle}.
```

Every vector $`w`$ is obtained up to scale, including by a contraction $`M`$, and the maximum is precisely $`f(\rho)`$. Each such ratio on a mixture is a weighted average of the individual ratios, with weights proportional to success probabilities. This proves that adding classical mixtures does not increase the supremum. The filter is a proof device, since its congruence commutes with the formal identity extension on $`R`$.

If $`f_*=1`$, a sequence of normalized filtered inputs approaches $`\Omega`$ in trace norm. For example their trace distance with factor $`1/2`$ is at most the square root of one minus the overlap, by pure-state decomposition, the pure-state distance formula and concavity. Positivity on the original inputs implies positivity on the filtered ones. Continuity and the closed positive cone give $`J_\Phi\ge0`$. For a finite list, some probe itself has $`f=1`$, which forces full rank of $`r`$ and rank one of the whitened joint state by the trace bound above. This is exactly a pure full-Schmidt-rank probe. Conversely such a probe has $`f=1`$.

If $`f_*<1`$ choose $`c=1/f_*`$ and take the normalized generalized reduction map

```math
\Phi_c(a)=\frac{d\operatorname{Tr}(a)I-ca}{d^2-c}.
```

It is positive and trace preserving since $`1<c\le d`$. Every tested joint output is positive since

```math
d I\otimes r-c\rho\ge0\quad\Longleftrightarrow\quad c f(\rho)\le1 .
```

Yet $`J_{\Phi_c}=(I\otimes I-c\Omega)/(d^2-c)`$ has a negative eigenvalue. This example respects the spectator product tests exactly. Only admissibility on the specific joint domain is assumed. For instance if only states of Schmidt number at most three can be prepared, $`f_*\le3/4`$ by convex mixtures, and $`c=4/3`$ already defeats the implication. This includes any reference restricted to a three-dimensional subspace.

The use of a supremum is essential for infinite families. Let $`0<t<1/4`$, $`v_t=\sqrt{1-3t}|00\rangle+\sqrt t\sum_{i=1}^3|ii\rangle`$. For $`(1-t^2)|v_t\rangle\langle v_t|+t^2 I/16`$ the reference filter with diagonal $`(\sqrt{t/(1-3t)},1,1,1)`$ succeeds with probability $`4t`$ on the pure component and converts it to $`\Omega`$. The noise weighs at most $`t^2`$ before conditioning. Thus $`f_*=1`$ even though the probes are mixed and their limit is a product. Low success probabilities make this inference sensitive to calibration errors.

## Stability under mixedness and imperfect spectator action

Write $`q=1-f(\rho)`$ for one probe with $`q<1/(2d)`$. Its reference marginal is necessarily nonsingular. Allow $`\|(\Phi\otimes{\rm id})(\rho)-\omega\|_1\le\delta`$ for a physical joint output $`\omega`$. This is an error bound on the identified action, not just a reference-marginal error. It can also be propagated by signed preparation identities as in Section 2 of [the main text](proof.md). Then

```math
\Delta(\Phi)\le\min\left\{d-1,\frac{2d q+\delta/\lambda_{\min}(r)}{1-2d q}\right\}. \tag{9}
```

The bound degrades with the smallest reference population for nonzero calibration error. With exact spectator action the dependence on $`q`$ is linear near zero.

**Proof.** Use the channel-distance identity (2) in [the sharp disturbance bound](sharp.md), and write $`t=\Delta(\Phi)`$ in the remainder of this proof. Whiten on $`R`$ by $`r^{-1/2}/\sqrt d`$. The resulting input $`\sigma`$ is normalized, has marginal $`I/d`$, and has top eigenvalue $`f=1-q`$. By the normalized Choi construction it is the Choi state of a channel

```math
\mathcal E(a)=KaK^\dagger+\mathcal R(a).
```

Take $`K`$ from the top eigenvector weighted by $`\sqrt f`$ and let $`\mathcal R`$ be the other Kraus terms. Then $`D=I-K^\dagger K\ge0`$, $`\operatorname{Tr}D=dq`$ and $`K^\dagger K\ge(1-dq)I`$. Thus $`K`$ is invertible. The map $`\Phi\circ\mathcal E`$ is trace preserving. Its Choi matrix differs from a positive matrix by trace norm at most $`\delta/[d\lambda_{\min}(r)]`$, by applying the same whitening to the outputs. The negative trace is at most that much. In fact it is at most $`\delta/[2d\lambda_{\min}(r)]`$, since the *original* output difference has trace zero, and a congruence can increase the trace of its negative part by at most the squared operator norm. Specifically, write the original difference as positive part minus negative part and test the filtered difference on its negative projector. By the explicit Choi repair in Section 2 of [the main argument](proof.md),

```math
\|\Phi\circ\mathcal E\|_\diamond\le 1+\delta/\lambda_{\min}(r).
```


Precompose with $`a\mapsto K^{-1}aK^{-\dagger}`$, of diamond norm at most $`1/(1-dq)`$. Composing the same map into $`\mathcal R`$ gives a CP map with effect $`K^{-\dagger} D K^{-1}\le[dq/(1-dq)]I`$. Here the diamond norm of a CP map equals the operator norm of its effect by positivity on joint states and (2)'s pure-input norm formula, which applies to all Hermiticity-preserving maps. The triangle inequality and submultiplicativity now give

```math
1+t \le \frac{1+\delta/\lambda_{\min}(r)}{1-dq}
           +(1+t)\frac{dq}{1-dq}.
```

Rearranging proves (9). For a positive trace-preserving path map, the cap follows from (3) in [sharp.md](sharp.md).

The linear order in $`q`$ at $`\delta=0`$ cannot be improved uniformly. Include product tests and the single noisy Bell probe $`(1-u)\Omega+u I/d^2`$. Then $`f_*=1-u(1-1/d^2)`$ for small $`u>0`$. The example $`\Phi_{1/f_*}`$ passes, yet its trace-norm distance on $`\Omega`$ alone to any channel is at least twice its negative Choi trace, $`2(1/f_*-1)/(d^2-1/f_*)`$. The coefficient in (9) is an upper bound, not an optimality claim.

**Context.** The reduction map, local filtering, Schmidt number and the family of $`k`$-positive maps are established tools. See [Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9708015) and [Terhal and Horodecki, Lemma 2](https://arxiv.org/pdf/quant-ph/9911117). Here the normalization uses the reference marginal of **each** probe, giving the preparation-set criterion and the explicit conditioning estimate. [sharp.py](sharp.py) checks the examples and the threshold eigenvalue tests.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
