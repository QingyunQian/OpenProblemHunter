# Dyadic thermal trace bounds and a conditional vacuum criterion

## Revised result

Finite entropy loss bounds a sum of thermal windows. The old iterated-limit assumption was equivalent to the desired vacuum decay. The revised sufficient condition requires uniformity down to a fixed observation scale. Its derivation and general IR uniqueness remain open.

### Logical strength of the comparison

Write $`I(K,R)`$ for the normalized thermal average in condition 1. For fixed $K\ge2v$ the estimate below forces $I\to0$. For $`A=R^2 C_\infty(vR)\ge0`$ and any fixed $`M>0`$ one has $`0\le A-[A-MI]_+\le MI`$. Thus taking the large-$`R`$ limsup and then sending $K$ to infinity gave precisely the vacuum condition, even with an error vanishing in the same iterated sense. The revised supremum uses the **same** $`R_0`$ for all $K$. It compares temperatures even at finite separation. It is a separate hypothesis, not a consequence of the integral estimate.

[Kusuki, eq. (27)](https://arxiv.org/abs/2612.21074) already obtains $`D(B)\to0`$. For $a\le v\le b$ and $KR\le B\le2KR$, $K\ge2b$, the pointwise bound below gives $`R^2 C_B(vR)\le3K D(B)/(4a^3)`$. This proves decay throughout each fixed-$`K`$ window. In contrast the integral proof needs no third-derivative estimate as in eq. (26). Summing the window bound at $`R_j=2^j R`$ telescopes to at most $`3K e(KR)/(4a^3)`$, rather than estimating each term by the same entropy tail. [Friedan and Konechny, §4, eqs. (25) and (47)](https://arxiv.org/abs/hep-th/0512023) already give the passage from vacuum decay and a local unitary limit to scalar trace and conformality. The connected-cluster argument below concerns the additional uniqueness question.

There are two separate issues, gluing of subsequential limits and uniqueness of the resulting boundary data. Here is an unconditional window estimate in the gradient-formula regime, a conditional criterion addressing both issues, and a demonstration of the limitation of a gradient-only argument.

## A positive observable at every observation scale

Let $B$ be inverse temperature and $\theta$ the Hermitian boundary trace in the gradient formula. Remove its scalar part by using the connected function $`C_B(u)=\langle\theta(u)\theta(0)\rangle_{B,c}`$ for $`0<u<B`$. With dimensionful trace conventions the [Friedan–Konechny formula](https://arxiv.org/abs/hep-th/0312197) reads

$$
D(B)=-\frac{ds}{d\log B}
=B\int_0^B (1-\cos(2\pi u/B))C_B(u)\,du .
$$

We use the domain in which the weighted form is the separated-point integral (identity terms cancel and contact ambiguities through first derivatives are killed by the double zero). By positivity $`C_B`$ is nonnegative, symmetric and decreasing up to $B/2$. In an energy basis, after centering the operator, each unordered transition gives a nonnegative multiple of $`\cosh((E_i-E_j)(B/2-u))`$. The same argument holds for the positive thermal spectral measure by approximation.

Let $`s_*`$ be the finite limit, using the [entropy lower bound allowed in the question](https://arxiv.org/abs/2612.21074), and $`e(R)=s(R)-s_*`$. For $`0<x\le B/2`$,

$$
D(B)\ge B\,C_B(x)\int_0^x 8u^2/B^2\,du
=\frac{8x^3}{3B}C_B(x).
$$

This only uses one half of the circle. Thus for $K\ge 2b$ and $`0<a\le b`$,

$$
\int_{KR}^{2KR}\sup_{a\le v\le b}R^2 C_B(vR)\,\frac{dB}{B}
\le \frac{3K}{4a^3}\,[s(KR)-s(2KR)] .
$$

In particular the **same** $`B_R\in[KR,2KR]`$ controls the entire interval with the right side divided by $\log 2$. We can even take $`K=K(R)\to\infty`$ with $`K(R)e(R)\to0`$, for example $`K=\max(2b,1/\sqrt{e(R)})`$ when $`e(R)>0`$, and any diverging choice if the tail is zero. Then $`B_R/R\to\infty`$ and the rescaled trace covariance tends uniformly to zero on each fixed compact interval of positive separations. To choose one sequence for all intervals, minimize $D$ instead of $C$ in that window, using $`\int D\,d\log B\le e(KR)`$. The pointwise estimate then holds simultaneously for every $`x\le B_R/2`$.

There is also an unconditional fixed-ratio consequence. For $`R_j=2^j R_0`$, integrate $`R_j^2 C_{uR_j}(vR_j)`$ in $d\log u$ over $`[K,2K]`$ and sum in $j$. The bound telescopes, giving a finite series for almost every $u$ in that window, uniformly on the indicated compact set of $v$. No pointwise limit of the beta function was used.

## A sufficient endpoint criterion

The following extra conditions can be tested on correlation functions. They make no compactness assumption on coupling coordinates.

1. **Thermal comparison.** For each fixed $`v>0`$ the vacuum trace obeys

$$
\lim_{K\to\infty}\sup_{R\ge R_0}
\left[R^2 C_\infty(vR)
-\frac{1}{\log 2}\int_{KR}^{2KR} R^2 C_B(vR)\,\frac{dB}{B}\right]_+=0.
$$

Here the fixed lower cutoff is independent of K. This uniform comparison is an extra assumption. Only one direction of comparison is needed. This is a condition on a two-point function, not convergence of all rescaled bulk data.
2. **Local scaling compactness.** The rescaled vacuum data are relatively compact for separated correlators, with a continuous scale trajectory. Every cluster has a local unitary boundary reconstruction with the same bulk, including the rescaled boundary trace and the stress Ward identity away from contacts. The reconstruction may have finitely many vacuum sectors. Use centered trace differences if the identity counterterm diverges.
3. **Separation of endpoints.** The allowed conformal cluster data in the bulk correlator topology form a totally disconnected set. Countably many possible sets of data suffice in the metrizable topology of local uniform convergence. This condition may fail for moduli spaces.

Then the trajectory has the unique conformal limit requested. In fact, first keep $K$ fixed in the window estimate and take $R\to\infty$, then use condition 1. This proves $`R^2 C_\infty(vR)\to0`$ for every $`v>0`$, not just along the thermal good scales. In each reconstructed limit the centered boundary trace has zero separated two-point function. Reflection positivity gives a null insertion when it acts on the vacuum, by reflecting at half the separation. Equivalently all nonconstant spectral weights vanish. In a local vacuum sector the insertion is zero at separated points by vacuum separation for the local algebra (or the boundary state-operator null-field argument under the corresponding reconstruction axiom). Explicitly it annihilates the dense set obtained by acting on the vacuum in a spacelike separated open bulk region, using locality and the vacuum cyclicity property there. This step requires that local vacuum property in condition 2. A surviving constant has zero tangential derivative. The boundary energy Ward identity $`T_{x\tau}(0,\tau)=\pm\partial_\tau\theta`$ gives conformal stress gluing in each sector, as in the [infrared analysis](https://arxiv.org/abs/hep-th/0512023).

Finally project to just the normalized bulk data of the question. Their cluster set is the intersection of nested closures of continuous trajectory tails. Each tail closure is connected and compact, so the intersection is nonempty and connected. Condition 3 reduces it to one point. Relative compactness now gives full convergence. In particular, subject to the first two conditions, failure of uniqueness requires a nontrivial connected continuum of distinguishable conformal clusters. Two isolated candidate boundaries alone cannot generate wandering.

## Why finite entropy loss is insufficient as an abstract argument

On a cylinder $`(r,\phi)`$ with $\phi$ periodic take the analytic metric $`dr^2+(d\phi-dr)^2`$ and entropy $`s=(1+r)e^{-r}`$ in the region $r\ge0$. The negative gradient trajectory from $`r>0`$ satisfies in logarithmic scale time

$$
\dot r=\dot\phi=r e^{-r},\qquad -\dot s=r^2e^{-2r}.
$$

It approaches $r=0$ at the ultraviolet end with a limiting angle. In the infrared $r\to\infty$, entropy loss is finite and speed tends to zero, but the bounded analytic observable $e^{i\phi}$ has the entire circle as cluster set. This example is **not a boundary CFT**. It shows precisely why even a smooth finite-dimensional gradient estimate and a finite ultraviolet endpoint do not prove the requested assertion. Deriving the thermal comparison and local reconstruction from the original hypotheses, and controlling wandering on conformal moduli, remain open.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
