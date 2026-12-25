# An exact molecular point-to-set length hidden by a fixed-count positional overlap

Partial result for a one-dimensional single-file liquid of polar dumbbells with gap-independent coupling and an assumed competing crystal energy. Both molecular positions and orientations equilibrate in each fixed-count cavity.

For an invariant two-molecule motif the growing orientational length survives, with a negative connected bulk tail. The amplitude gets small on cooling. The centered position overlap misses this growth. Positions are temperature independent by construction because the coupling ignores gaps. This is a one-dimensional existence example with a stipulated crystal branch.

## Model and ensemble

Use a narrow channel of lattice spacing one. Occupancy is zero or one. Rigid heteronuclear dumbbells are axially aligned by confinement but may point either way, $`\sigma=\pm1`$. Rotations about their own axes are immaterial. On the liquid branch take filling $`p=4/5`$, hard cores and energy $`-\sum_j\sigma_j\sigma_{j+1}`$ where indices here run over consecutive **particles**, skipping gaps. This interaction is independent of gap length. The equilibrium measure at fixed count is uniform over center sets times the one-dimensional Ising measure on their ordered list. Equivalently, in the infinite liquid, centers are Bernoulli and successive particles have transition probability $`(1+\lambda ss')/2`$, $`\lambda=\tanh(1/T)`$.

For an explicit melting reference take the hard polymorph limit. A local packing label must agree between adjacent cells. In the crystalline packing impose the repeated four-occupied one-vacant cell (including its translations) and all axes parallel, energy $`-2`$ per particle. In the liquid packing use the preceding rules. This is an infinite interface cost limit, with the metastable liquid obtained by constraining the packing label. The free energy per liquid particle is $`-T[\log(2\cosh(1/T))+H(p)/p]`$, with $`H`$ binary entropy in nats, versus $`-2`$ for the crystal. The liquid wins at high temperature and is supercooled at all three temperatures below. One may use vacancy hops and orientation reversals with detailed balance on the liquid branch, for example with an additional positive Arrhenius mobility. No dynamic arrest assumption enters the equilibrium result.

## Motif and experiment

Let the two middle sites be 0 and 1 in an interval of $`m=2R+2`$ sites (radius $`R+1/2`$ about their midpoint). Freeze the exterior of an equilibrium draw, including orientations. Equilibrate two independent interiors with the original number $`N`$ of particles. The exterior fixes the directions $`s_L,s_R`$ of the closest particles on both sides. In the infinite liquid $`N`$ is binomial $`(m,p)`$ and, given $`N`$, the product $`S=s_Ls_R`$ has probability $`D_N/2`$ for its specified sign, $`D_N=1+S\lambda^{N+1}`$.

Let $`P=n_0n_1`$. For a complete pair with centers $`r_i`$ and head directions $`e_i`$ set
```math
 M=\tfrac12 P(e_0-e_1)\cdot(r_1-r_0)/|r_1-r_0|.
```
Use zero if incomplete. The relative difference and the bond transform together under rotations. Both reverse on exchange. Thus the descriptor requires no external direction. In the one-dimensional encoding it is $`P(\sigma_0-\sigma_1)/2`$. It distinguishes head-to-head and tail-to-tail contact. The former sum of axes failed the half-turn test and is withdrawn. The overlap is $`M^{(1)}M^{(2)}`$. Compare it to $`(P^{(1)}-u_N)(P^{(2)}-u_N)`$ where $`u_N=N(N-1)/(m(m-1))`$.

## Finite cavity formulas

The conditional center distribution stays uniform at fixed $`N`$ since summing the spins with frozen ends gives the same bridge weight for every positional configuration. Thus the centered position overlap has zero mean and second moment $`\mathbb E[u_N^2(1-u_N)^2]`$. With only the bulk subtraction the mean instead equals

```math
\mathbb E[u_N^2]-p^4=\frac{4p^3(1-p)}m+\frac{2p^2(1-p)^2}{m(m-1)}.
```

This temperature-independent tail is entirely from sharing a count.

For $`N\ge2`$ define

```math
H_N=\sum_j\frac{\binom Rj\binom R{N-2-j}}{\binom{2R}{N-2}}\lambda^j .
```

Given a complete pair, $`j`$ particles lie to its left and $`N-2-j`$ to its right. The mean spin at particle index $`k`$ from the left is $`(s_L\lambda^k+s_R\lambda^{N+1-k})/D_N`$ by multiplying the two transition kernels. The bond mean at adjacent indices is $`(\lambda+S\lambda^N)/D_N`$. Thus

```math
A=\mathbb E[M\mid N,s_L,s_R]=u_N\lambda(1-\lambda)H_N(s_L-s_R)/(2D_N),\quad
B=\mathbb E[M^2\mid N,s_L,s_R]=u_N(1-\lambda)(1-S\lambda^N)/(2D_N).
```

Set both zero for $`N<2`$. The mean orientational overlap is $`Q_R=\mathbb E A^2`$ and its variance is $`\mathbb E B^2-Q_R^2`$. The one-bond fluctuations need not vanish as the mean decays.

## Bulk and cavity lengths

Put $`t=1-p+p\lambda`$. Two nonoverlapping complete bonds at site displacement $`r\ge2`$ have unconditional correlation $`-p^4(1-\lambda)^2\lambda t^{r-2}/4`$ by summing the four endpoint correlations and averaging the intervening Bernoulli count. Indeed with $`b`$ intervening particles the four terms are proportional to $`2\lambda^{b+2}-\lambda^{b+1}-\lambda^{b+3}`$. The bulk motif mean is zero by spin reversal, and the length is taken from the magnitude. The positional connected correlation vanishes there. Hence $`\xi_{\rm bulk}=-1/\log t`$.

Summing over $`S`$ gives $`Q_R`$ equal to $`\lambda^2(1-\lambda)^2\,\mathbb E[u_N^2 H_N^2/(1-\lambda^{N+1})]/2`$ (zero summand for incomplete counts). One factor of $`u_N`$ turns the binomial law into $`p^2`$ times the law of $`N=2+\mathrm{Bin}(2R,p)`$. The remaining factor is bounded above by one and below by an inverse polynomial, and the denominator is between $`1-\lambda^3`$ and one for $`N\ge2`$ at fixed positive temperature. For the exponential rate it therefore suffices to average $`H_N^2`$ under this shifted law.

Choose independent random $`R`$-subsets of the same $`2R`$ Bernoulli sites. Their particle counts are conditionally independent given the occupied set, each with the hypergeometric law above. An intersection of size $`j`$ gives a weight $`t^{2R-2j}(1-p+p\lambda^2)^j`$. Thus the relevant sum is

```math
\binom{2R}R^{-1}\sum_j\binom Rj^2 t^{2R-2j}(1-p+p\lambda^2)^j .
```

Bound the sum of squares between the square of the sum divided by $`R+1`$ and that square itself. Taking logarithms per radius gives

```math
\xi_{\rm PTS}^{-1}=-2\log[(t+\sqrt{1-p+p\lambda^2})/2].
```

Both lengths grow on cooling and their ratio approaches one half for PTS over bulk. This is orientational growth missed by positions alone. Only opposite exterior orientations contribute to the mean overlap. At fixed radius that event becomes rare on cooling. A diverging length need not give an increasing overlap amplitude.

| T | bulk length | PTS length | mean at R=12 | standard deviation at R=12 |
|---:|---:|---:|---:|---:|
|1|4.726|2.402|4.247566e-05|0.07775205|
|0.75|9.111|4.591|0.0001982009|0.04258779|
|0.5|34.246|17.155|0.0002249287|0.01659239|

At the same radius the centered position overlap has standard deviation 0.2184 at all temperatures. The program also evaluates radii 1, 4 and 32.

## Context and sources

The motivation is the generalized point-to-set approach of the cited work. The calculation here uses an ordered-particle Ising bridge, then performs the positional and cavity-count averages separately. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3314) · [arXiv 1511.03573](https://arxiv.org/abs/1511.03573)
