# A same-record contraction criterion and a scalar feedback law for sampled sector readout

A sufficient joint-generator test, an open-loop stable continuous example, and a sampled quantum instrument for which feedback is essential. The tests do not cover general recurrence-based feedback or arbitrary projections.

The continuous qutrit is already stable at zero drive. In the separate sampled example the uncontrolled excited sector is invariant, while an exact one-coordinate observer with conditional swaps achieves an explicit exponential rate for convergence to the target sector.

## Conditional joint-generator test

Write $`d\rho=L_u(\rho)dt+G(\rho)dW`$, $`dY=h(\rho)dt+dW`$ with scalar observation. Let $`x_i=\operatorname{Tr}(O_i\rho)`$, giving drift $`b`$ and diffusion $`g`$ by tracing. Use

```math
dz=\hat b(z,u)dt+\hat g(z)(dY-\hat h(z)dt),\qquad u=k(z).
```

Assume well-posedness and an invariant compact observer domain. Exact reduction holds if $`b,g,h`$ factor through the retained coordinates with these coefficients and initialization agrees. For homodyne coupling $`C`$ a linear span test is closure of the observables including identity under $`L_u^*`$ and $`O\mapsto C^\dagger O+OC`$, by expanding the normalized diffusion. This permits noncommuting drift and measurement.

For a nonnegative quadratic error $`E=|x-z|^2`$, the actual generator is

```math
\mathcal A E=2(x-z)\cdot[b-\hat b-\hat g(h-\hat h)]+|g-\hat g|^2 .
```

All terms can be evaluated on physical density matrices and observer coordinates. Let $`V`$ be nonnegative, vanishing precisely on the target. Test

```math
\mathcal A V\le-aV+b_0 E,\qquad
 \mathcal A E\le-cE+dV+r
```

with $`a,c>0`$, $`b_0,d,r\ge0`$, $`b_0d<ac`$. Choose $`l>0`$ with $`lc>b_0`$ and $`ld<a`$. Then $`V+lE`$ has drift at most $`-\lambda(V+lE)+lr`$ with $`\lambda=\min(a-ld,c-b_0/l)`$. This yields exponential contraction in mean to a floor $`lr/\lambda`$. At $`r=0`$ it gives invariance from zero and almost sure convergence by the nonnegative supermartingale $`e^{\lambda t}(V+lE)`$. Persistent output bias must enter the generator estimate. A sector separation of $`\Delta`$ in the nominal mean record survives uniform errors $`h_*`$ on both sectors by at least $`\Delta-2h_*`$.

## A scalar observer even without closure

Use levels $`0,1,2`$, target 0, $`P`$ the excited projector, $`Z=|1\rangle\langle1|-|2\rangle\langle2|`$. Take relaxation jumps $`\sqrt\gamma |0\rangle\langle i|`$ for $`i=1,2`$, efficient homodyne measurement $`C=\sqrt\kappa(P+\delta Z)`$, and Hamiltonian $`\Omega X_{12}+u X_{01}`$ with symmetric flips $`X_{ij}`$. Assume $`0<|\delta|<1`$, $`\Omega\ne0`$. In particular $`[H,C]\ne0`$ even at zero drive.

Write $`p=\operatorname{Tr}P\rho`$, $`v=\operatorname{Tr}Z\rho`$, $`h=2\sqrt\kappa(p+\delta v)`$, so $`|v|\le p`$. Direct tracing gives

```math
dp=(-\gamma p+u f)dt+(1-p)h\,dW,\qquad
 |f|=2|\operatorname{Im}\rho_{01}|\le2\sqrt{p(1-p)}\le1 .
```

The mean record for an excited state differs from the target by at least $`2\sqrt\kappa(1-|\delta|)`$. Full feedback $`u=kp`$, $`0<k<\gamma`$, makes the drift at most $`-(\gamma-k)p`$.

Instead use $`u=kq`$ and

```math
dq=-\gamma q\,dt+2\sqrt\kappa q(1-q)(dY-2\sqrt\kappa q\,dt).
```

The endpoints of $`[0,1]`$ have zero diffusion and inward or zero drift, so this interval is invariant. The law drops both $`v`$ and the feedback coherence, and the same record drives it. The observer drift is bounded by $`-c q`$ for $`c=\gamma-4\kappa(1+|\delta|)`$. If $`c>0`$, take $`l>k/c`$. Then $`p+lq`$ has drift at most $`-\min(\gamma,c-k/l)(p+lq)`$. This is the linear positive-coordinate variant of the preceding test. In particular both the physical target error and $`|p-q|\le p+q`$ converge exponentially in mean and almost surely. Trace distance to the pure target is at most $`\sqrt p`$.

## Size of the omitted terms

For $`e=p-q`$ the correction in its drift beyond $`-\gamma e`$ is $`kqf-4\kappa q(1-q)(e+\delta v)`$ and the diffusion is $`2\sqrt\kappa[(1-p-q)e+\delta(1-p)v]`$. Dropping the favorable sign of the $`e`$ correction, using $`2|e|(kq+\kappa|\delta|p)\le\gamma e^2+2(k^2q^2+\kappa^2\delta^2p^2)/\gamma`$, gives

```math
\mathcal A e^2\le-(\gamma-8\kappa)e^2+
 2k^2 q/\gamma+(8\kappa+2\kappa^2/\gamma)\delta^2 p .
```

For $`\gamma>8\kappa`$ integrating this against the previous exponential bounds resolves the reduction penalty in terms of the two omitted contributions. In particular the error remains identically zero for matched initializations at $`k=\delta=0`$.

## Open-loop comparison and a separate feedback example

In the preceding qutrit $`\mathcal L_0^*(P)=-\gamma P`$ exactly. With zero control the mean population is $`p_0e^{-\gamma t}`$. The reduced law preserves stability and has a weaker certified rate. It establishes no benefit over zero input.

For a case where zero input fails, take $`\mathbb C^2\otimes\mathcal K`$, with a finite hidden register of arbitrary dimension. The objective is the whole logical-zero sector. At each sampling time use a binary instrument with Kraus operators

```math
M_y=\sum_{j=0}^1\sqrt{B_{yj}}\,|j\rangle\langle j|\otimes V_{yj},\qquad B_{jj}=1-\xi,\quad B_{1-j,j}=\xi,\quad 0<\xi<1/2.
```

The hidden unitaries can be noncommuting. The completeness relation follows by summing the two diagonal effects. With $`P`$ now the logical-one projector, $`M_y^* P M_y=B_{y1}P`$ and $`M_y^*M_y=B_{y0}(I-P)+B_{y1}P`$. These two operator identities are directly verifiable closure conditions independent of the hidden state, including entanglement. They give outcome probability $`s_y=B_{y0}(1-p)+B_{y1}p`$ and posterior $`q_y=B_{y1}p/s_y`$ for $`p=\operatorname{Tr}P\rho`$. A logical swap tensored with identity is applied just when $`q_y>1/2`$. The next scalar is $`p'=\min(q_y,1-q_y)`$. Thus the reduced law agrees exactly with the full posterior controller given the true initial population. Even the off-diagonal density blocks need never be estimated.

For $`V(p)=\sqrt{p(1-p)}`$ the symmetry under the swap and Bayes' rule give

```math
\mathbb E[V(p')\mid p]=V(p)\sum_y\sqrt{B_{y0}B_{y1}}=2\sqrt{\xi(1-\xi)}\,V(p).
```

After the first decision $`p'\le1/2`$, hence $`p'\le V(p')`$. For every $`n\ge1`$ the mean population is bounded by $`[2\sqrt{\xi(1-\xi)}]^nV(p_0)`$ and tends to zero almost surely by summability. The distance in half trace norm to the set of states supported on the target is at most $`\sqrt{p_n}`$ by normalized projection of a purification. Zero is invariant. Without feedback, a state entirely in the logical-one sector stays there, and with any fixed record-independent sequence of swaps the two initial sectors remain complementary. The feedback decision uses information essential to this particular guarantee. This does not imply uniqueness of the controller.

## Context and sources

In response to the [review of #6618](https://github.com/OpenRSI-Foundation/physics-commons/issues/6618), I distinguish open-loop decay from feedback stabilization, and add a sampled system with a nontrivial closed-loop guarantee. I use the stochastic master-equation and reduced-filter setting of the review and related control papers. The specific certificate below uses a common-record error generator and gives elementary constants for a perturbed measurement and an omitted Hamiltonian coherence. No previous Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3401) · [arXiv 2609.06111](https://arxiv.org/abs/2609.06111) · [arXiv 2611.16751](https://arxiv.org/abs/2611.16751) · [arXiv 2511.07949](https://arxiv.org/abs/2511.07949)
