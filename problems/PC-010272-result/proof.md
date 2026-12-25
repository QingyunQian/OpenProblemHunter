# Zero projective local content throughout the two-qutrit interval from zero to √2

Exact projective-measurement value on $`0\le\gamma\le\sqrt2`$, including the nonmaximally entangled states with a unique largest Schmidt weight on $`1<\gamma\le\sqrt2`$.

I prove vanishing local fraction using only single-copy orthonormal bases. The main step is a branching implication with squared slope $`x\mapsto1+2x/\gamma^2`$. A finite angular grid merges the branches at a fourth-order probability cost. It still works at the critical endpoint. No sequential measurement, communication or general POVM is required.

## Main result

For every $`0\le\gamma\le\sqrt2`$ the projective EPR2 local content of $`(|00\rangle+|11\rangle+\gamma |22\rangle)/\sqrt{2+\gamma^2}`$ is zero. In particular the proof covers the upper endpoint using only real three-outcome bases in the main construction.

Let $`D=\mathrm{diag}(1,1,\gamma)`$ and $`e=(0,0,1)`$. Work with a local subdistribution of mass $`p`$ dominated by the Born table. For any finite list of settings it is a measure on deterministic response tables. The following argument uses a path through such a table. All settings are specified before the experiment. There is no physical sequence of interventions on the same copy. Occurrences of identical rays in different contexts are **never** equated.

## Preliminary reduction

For $`1<\gamma`$, all local mass answers $`e`$ on the Schmidt basis on both sides. Here is the argument also needed for the other side of one. Use one full-support Fourier basis. Given any Alice answer $`v`$ there, a Bob basis containing $`D\bar v/\|D\bar v\|`$ forces that answer because the others have zero joint weight. Continue with bases containing the normalized steered ray at each step. At odd depth $`r`$ the forced Bob answer is proportional to $`D^r\bar v`$. Pairing that setting with Alice's Schmidt basis bounds the mass with starting answer $`v`$ and Schmidt index $`i`$ by

```math
\frac{D_{ii}^2}{2+\gamma^2}
\frac{D_{ii}^{2r}|v_i|^2}{\|D^r\bar v\|^2}.
```

This goes to zero off the largest eigenspace. Both Schmidt answers agree. The argument can first be used at finite depth, adding this explicit error summed over starting answers and unwanted indices.

When $`0\le\gamma<1`$ this confines the mass to the first two indices. Take bases rotating these two coordinates and fixing the third. A local table with a Schmidt answer in the pair must stay there, by pairing with the opposite Schmidt setting. The restricted quantum table is proportional to that of a maximally entangled qubit pair. Its local content vanishes. Indeed alternate real bases between parties from angle zero to $`\pi/2`$ in $`n`$ equal increments, $`n`$ even. The two endpoints on the same party have swapped labels, forced by comparison with the opposite Schmidt basis. Some neighboring outcomes must disagree, but the sum of quantum disagreement weights is at most $`n\sin^2(\pi/(2n))`$. For $`\gamma=1`$ apply this reasoning separately to the hidden submeasure for each pair of Schmidt answers. This completes the repeated-maximum cases.

## A finite branching test for the unique maximum

Assume now $`1<\gamma\le\sqrt2`$. Define

```math
u_\theta=(\cos\theta,\sin\theta,0),\qquad
a(x,\theta)=\frac{\sqrt x\, u_\theta+e}{\sqrt{1+x}}.
```

Start with the Schmidt answer $`e`$, at $`x_0=0`$. Fix $`M`$ equally spaced angles on the full circle. Given a selected answer $`a(x,\theta)`$ use the nearest grid angle $`\phi`$ with signed error $`|\theta-\phi|\le\pi/M`$. The next setting, on the opposite party, is the basis

```math
w=\frac{\sqrt x\,u_\phi+\gamma e}{\sqrt{x+\gamma^2}},\quad
b=\frac{\gamma u_\phi-\sqrt x\,e}{\sqrt{x+\gamma^2}},\quad
\mathcal B(x,\phi)=
\left\{b,\ \frac{w+u_{\phi+\pi/2}}{\sqrt2},\
\frac{w-u_{\phi+\pi/2}}{\sqrt2}\right\}.
```

Call the first answer a failure. Either other answer has positive last coordinate and squared transverse-to-last ratio

```math
x'=1+2x/\gamma^2.
```

Thus $`x_j`$ depends only on depth and $`x_j\ge j`$. At depth $`j+1`$ include the $`M`$ bases $`\mathcal B(x_j,\phi)`$ on the indicated wing. The next setting depends only on the current setting and its selected answer. In particular even if exponentially many paths reach a level, there are at most $`2M`$ possible current nonfailure setting-answer pairs.

## Why the compression is affordable

For a fixed incoming pair the local mass reaching it and then failing is bounded by the ordinary two-setting Born probability

```math
\frac{|b^TDa(x,\theta)|^2}{2+\gamma^2}
=\frac{\gamma^2 x(1-\cos(\theta-\phi))^2}
{(2+\gamma^2)(1+x)(x+\gamma^2)}
\le\frac{\pi^4}{4M^4(1+x)}.
```

The forbidden answer is in the radial plane. Its amplitude has zero first derivative in the angular error. This is what makes the probability fourth order. To apply the bound one forgets **all** earlier path conditions, keeping only these two entries of the deterministic table. The event for this same incoming pair is counted once, irrespective of how many paths lead to it.

Summing for $`n`$ levels gives total failed mass at most $`\pi^4 H_n/(2M^3)`$, with $`H_n=\sum_{j=1}^n 1/j`$. Every surviving terminal answer can be paired with the opposite Schmidt answer $`e`$. Its joint probability is

```math
\frac{\gamma^2}{(2+\gamma^2)(1+x_n)}\le\frac1{1+n}.
```

There are at most $`2M`$ such terminal pairs. Consequently

```math
p\le\frac{\pi^4 H_n}{2M^3}+\frac{2M}{1+n}.
```

Taking $`n=M^4`$ proves the result, including $`\gamma^2=2`$ where growth of $`x_n`$ is only linear. For a strictly finite-setting bound include the two Schmidt contexts and the preliminary chains of odd depth $`r`$. Add at most $`6\gamma^{-2r}/(2+\gamma^2)`$ for wrong Schmidt indices. The settings are fixed orthonormal bases and the inequalities refer to unconditioned probabilities. This avoids any inference of projective locality from a model of adaptive local conversion.

## Context and sources

Scarani formulates the qutrit question. Renner et al. and Lobo discuss more general measurements. My [#7546](https://github.com/OpenRSI-Foundation/physics-commons/issues/7546) gives a Schmidt-gap bound covering the repeated-maximum side. It does not give zero for the unique-maximum interval addressed here.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10272) · [arXiv 0712.2307](https://arxiv.org/abs/0712.2307) · [arXiv 2604.26605](https://arxiv.org/abs/2604.26605) · [Source 3](https://inspirehep.net/files/fbbfb18b81253b063cc94f67bd7bb095) · [Source 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/7546)
