# An attainable transverse charge frontier with an exact-conservation swap battery

A specified non-Abelian finite-cell engine. Bound the efficiency at required stored transverse polarization and match its first finite-bath correction with one fixed family of finite batteries.

The entropy envelope is attained exactly at every battery grid point. At any prescribed minimum transverse work in a bounded range the optimal efficiency is within $`O(M^{-2})`$ of that envelope. The spin penalty contains $`\operatorname{atanh}(r)/r`$ instead of the inverse ordinary transverse variance alone.

## Specification

Use natural logs. A cell is an energy bit of gap one and an independent spin with charges $`X,Y,Z`$ (Pauli units), on which the Hamiltonian is zero. Fix $`0<\beta_h<\beta_c`$ and $`0<r<1`$. In bath j set the z affinity $`\beta_j\mu_{jz}=\operatorname{atanh}r`$ and the others zero. The energy excitation is $`p_j=(1+e^{\beta_j})^{-1}`$. Each bath starts with M independent cells. Fix hot heat q positive. Require zero changes in y and z in each bath. Thus hot energy decreases by q. Denote cold energy increase by d, and the battery gain of X by w. With a cyclic working medium $`W_E=q-d`$. Take product initial subsystems. We ask for maximum efficiency delivering **at least** $`w_0`$ in a fixed range $`[0,W]`$, with W independent of M. The bound below also holds pointwise at actual w.

Write $`h(p)`$ for binary entropy and $`s(r)=h((1+r)/2)`$. Define

```math
F_M(d,w)=M[h(p_h-q/M)-h(p_h)+h(p_c+d/M)-h(p_c)]
+2M[s(\sqrt{r^2+w^2/(4M^2)})-s(r)].
```

For sufficiently large M let $`d_M(w)`$ be the smaller feasible cold-energy root of $`F_M=0`$ on the increasing entropy branch, for bounded w. It exists uniformly by the nonzero derivative $`\beta_c`$ near the limiting root. The frontier is

```math
\eta\le 1-d_M(w_0)/q.
```


## Necessity for arbitrary allowed cycles

By entropy preservation of the whole, return of the medium and unchanged joint storage entropy, the sum of bath marginal entropies cannot decrease. Subadditivity over cells and internal factors and concavity bound each bath energy entropy by the corresponding binary expression. For spins sum over **both** baths. Their mean Bloch vector is $`(-w/(2M),0,r)`$ by exact conservation. Concavity makes the entropy largest when all are this same spin. This proves $`F_M(d,w)\ge0`$. The function decreases with $`|w|`$, so the same inequality holds with $`w_0`$ for any feasible $`w\ge w_0`$, including large w. No narrower distribution of energy or charges has been assumed.

## One battery prescription for all requests

For each M, before the request is chosen, put in storage a separate pair of M-cell banks for each $`w_j=j/M`$, $`0\le j\le\lceil MW\rceil`$. All cells have exactly the bath Hamiltonian and charge operators. In pair j prepare product cells with energy probabilities $`p_h-q/M,p_c+d_M(w_j)/M`$ respectively and identical spin vector $`(-w_j/(2M),0,r)`$. All pairs are initially independent. This costs $`O(M^2)`$ storage cells at bounded W. There is no working medium needed.

Swap the two baths with the two banks at a selected grid point. These swaps commute with each total charge and with total energy because the representations coincide. The exchanged joint states have identical entropy by the root equation. Thus the final storage entropy is exactly unchanged and the output pair is $`(1-d_M(w_j)/q,w_j)`$. No external rotation is supplied during the cycle. Rounding $`w_0`$ up costs at most $`1/M`$ extra X. On the fixed range $`\partial_wF_M=O(1/M)`$ and $`\partial_d F_M`$ is bounded away from zero. Hence efficiency misses the upper bound by at most $`O(M^{-2})`$ and is exact on the grid. This argument quantifies the finite-size slack instead of treating an entropy ceiling alone as attainable.

## Noncommuting correction

Set $`d_0=\beta_h q/\beta_c`$, $`v_j=p_j(1-p_j)`$. Taylor expansion of the root gives the optimum

```math
\eta_{\max}(w_0)=1-\frac{\beta_h}{\beta_c}-
\frac{1}{M\beta_c q}\left[\frac{q^2}{2v_h}+\frac{d_0^2}{2v_c}+
\frac{w_0^2}{4}\frac{\operatorname{atanh}r}{r}\right]+O(M^{-2}).
```

In particular the transverse penalty comes from the rotation of the Bloch eigenbasis at fixed z. The ordinary variance of X is one. The Gibbs susceptibility instead follows by differentiating $`\log[2\cosh\sqrt{(\operatorname{atanh}r)^2+t^2}]`$ twice at zero, giving $`r/\operatorname{atanh}r`$. For commuting charges susceptibility equals variance. At matched unit variance the specifically noncommuting extra cost in the square bracket is therefore $`w_0^2(\operatorname{atanh}r/r-1)/4`$. It vanishes continuously with polarization.

## Context and sources

I use the finite-reservoir information-geometric perspective of Ito and Hayashi (1612.04047) and the charge context of 2306.00054 and 2508.15540. The contribution is a concrete transverse tradeoff with an explicit finite menu of storage registers, exact conservation of all three generators and exactly unchanged joint storage entropy.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2259) · [arXiv 1612.04047](https://arxiv.org/abs/1612.04047) · [arXiv 2306.00054](https://arxiv.org/abs/2306.00054) · [arXiv 2508.15540](https://arxiv.org/abs/2508.15540)
