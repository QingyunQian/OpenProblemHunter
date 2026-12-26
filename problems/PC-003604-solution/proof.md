# The Rayleigh singularity is removable in the substrate problem

Under the fixed parameters in the question there is **no asymptotic logarithm**, even at the level of the optimized fourth-degree SOS upper bound with the resistive power constraint and the substrate in the background. There is a finite crossover. I give an explicit calculation of it below. For the Maxwell supremum $`M`$ of the stated enhancement I get the stronger conclusion

```math
M(L)=M_*+O(\sqrt{1-L/\lambda}),\qquad 1\le M_*<\infty.
 \tag{1}
```

The limit is defined by the grazing continuation of the half-space Green operator. The estimate is uniform over the binary designs. Both polarizations are included. It does not require a minimum feature size.

## 1. What the grazing order does

Take $`e^{-i\omega t}`$, lengths in inverse vacuum wavenumbers, period $`\ell=2\pi L/\lambda`$, interface $`z=0`$, design $`0<z<H`$ and observation $`H+d<z<H+d+R`$ with $`d>0`$. Use horizontal coordinate $`x/\ell`$ and normalized horizontal measure in all spaces, so the period factor cancels. Let $`\epsilon=1+\chi`$. Include the **fixed** substrate in the Green function $`G`$ and incident field $`E_b`$ (bare-substrate solution). Each Fourier harmonic has

```math
p=2\pi n/\ell,\quad q=\sqrt{1-p^2},\quad w=\sqrt{\epsilon-p^2},
 \qquad b=\begin{cases}w&{\rm TE},\\w/\epsilon&{\rm TM}.\end{cases}
```

Choose outgoing roots. In the TE electric component take $`v^\pm=1`$, and in the TM electric plane take $`v^\pm=(\pm q,-p)^T`$. For $`z>z'`$ the source-to-field kernel is

```math
\frac{i}{2q}\,v^+ e^{iqz}
 \left[(v^+)^T e^{-iqz'}+r(v^-)^T e^{iqz'}\right],
 \qquad r=\frac{q-b}{q+b}.
 \tag{2}
```

These are transposes. The scalar outgoing Green function solves $`(-\partial_z^2-q^2)g=\delta`$ and is $`i e^{iq|z-z'|}/(2q)`$. Applying $`I+\nabla\nabla^T`$ gives the transverse dyads and for TM a local $`-\hat z\hat z^T\delta(z-z')`$. For $`z<z'`$ replace the direct dyad and phase by $`v^-(v^-)^T e^{iq(z'-z)}`$, retaining the reflected term. Tangential matching at the interface gives $`q(1-r)=b(1+r)`$ for the indicated wave amplitudes. In TM the reflected tangential electric component has the opposite basis sign.

For $`n=\pm1`$ put $`q=it`$ where $`t=\sqrt{(\lambda/L)^2-1}`$. The apparent $`1/q`$ pole cancels. Indeed $`b(0)\ne0`$ by loss, $`r=-1+2q/(q+b)`$, and $`v^+-v^-=O(q)`$. The entire bracket in (2) is $`O(q)`$ uniformly for bounded heights. The same holds after combining direct and reflected terms below a source. The kernels after cancellation are analytic in $`q`$ at zero (keep the separate TM contact term). For instance the TE limit of (2) is $`z'+i/b(0)`$. By contrast, removing the substrate sets $`r=0`$ and leaves the free-space pole.

Here are details ensuring that no other part of the operator produces a log. Write $`G_D`$ for design-to-design, $`G_R`$ for design-to-observation. Then

```math
\|G_D(t)-G_D(0)\|_{2\to2}+
 \|G_R(t)-G_R(0)\|_{2\to\infty}=O(t)
 \tag{3}
```

and both limiting norms are finite. For $`|n|\ge2`$ the Fresnel denominators are nonzero. Indeed $`\Re w>0`$ and $`\Re(w/\epsilon)=\Re(w)(|w|^2+p^2)/|\epsilon|^2>0`$. For large $`|p|`$ use $`q,w=i|p|(1+O(p^{-2}))`$ separately and $`1+1/\epsilon\ne0`$. The coefficients $`r`$ and their logarithmic $`|p|`$ derivatives stay bounded by expansion in $`1/p^2`$. Each nonlocal kernel and its $`\ell`$ derivative are bounded by a constant times

```math
|n|(1+|n|a)e^{-c|n|a},\qquad a=|z-z'|\ \text{or}\ z+z'.
```

The contact term is constant in $`\ell`$. Integrating in either height gives uniform Schur bounds, sufficient by orthogonality. Across the gap $`a\ge d`$ one can even sum the pointwise bounds. These harmonics change by $`O(t^2)`$. The zero order is unchanged. This proves (3).

## 2. Uniformity in the optimized geometry

Write $`P=\chi E`$ on material, zero off it. With $`\eta=\operatorname{Im}\chi/|\chi|^2>0`$ put

```math
Q=\eta I+\operatorname{Im}G_D,\qquad
 C_I(P)=\operatorname{Im}\langle E_b,P\rangle-\langle P,QP\rangle,
```

using conjugate-first inner products on the design layer and operator imaginary part. $`Q\ge\eta I`$ since $`\operatorname{Im}G_D\ge0`$. To see the latter, integrate the wave equation for an arbitrary impressed polarization against the conjugate outgoing field. The imaginary work $`\operatorname{Im}\langle P,G_D P\rangle`$ equals the sum of the outgoing propagating flux at the top and $`\int_{z<0}\operatorname{Im}\epsilon\,|E|^2`$ in the substrate. Side terms cancel and the lower boundary term vanishes. Use finite Fourier sums then (3) and continuity at grazing.

For each mask let $`\Pi`$ be multiplication by its indicator. On its range the equation is

```math
A P=\Pi E_b,\qquad A=\Pi(\chi^{-1}I-G_D)\Pi.
```

The negative imaginary part dominates $`\eta I`$ there. This gives invertibility and inverse norm at most $`\eta^{-1}`$ (bounded below, closed range, trivial adjoint kernel). The bare field at normal incidence is independent of period in our coordinates. Thus $`\|P\|_2\le\|E_b\|_2/\eta`$ and by the inverse identity $`\|P(t)-P(0)\|_2=O(t)`$ uniformly. By (3) the same uniform continuity holds in sup norm for $`E_b+G_R P`$. The bare fourth-power integral is positive and fixed. Taking suprema over the same masks in the rescaled cell proves (1). The empty mask gives unity or can be approached with vanishing material. If a design is required to have fundamental period exactly $`\ell`$, small mask perturbations work by the same inverse bound applied to the restricted old equation, since the old field has absolutely continuous squared integral.

## 3. Why an optimized SOS bound cannot diverge either

Use the resistive constraint of [Chao, Hammond and Johnson, Eqs. (3)–(7)](https://arxiv.org/pdf/2502.09821), with the same background replacement as in (2). This constraint alone suffices. Work first in any exact finite Galerkin space and split complex coordinates into real ones. $`C_I=l\cdot P-P^TQP`$ is zero on solutions and may be relaxed to $`\ge0`$. Set $`B=\|l\|^2/\eta^2`$. Then

```math
B-\|P\|^2=(2/\eta) C_I+
 \|P-l/\eta\|^2+(2/\eta)P^T(Q-\eta I)P .
```

The last two terms are sums of squares. For a projected ellipsoid (minimize the cost over unretained coordinates), substitute the affine optimizing lift of the retained coordinates $`x`$ and add the squared norm of its discarded part to obtain the identical certificate for $`B-\|x\|^2`$. This uses orthonormal modes.

At each sample point put $`g=\|e+Dx\|^2`$ for the bare field and evaluation operator on retained modes. Take $`U=2\|e\|^2+2\|D\|^2 B`$. Then $`U-g`$ equals $`2\|D\|^2(B-\|x\|^2)`$ plus the SOS

```math
\|e-Dx\|^2+2 x^T(\|D\|^2 I-D^TD)x .
```

Multiply by $`U+g`$, itself SOS. Integration gives a degree-four SOS certificate for $`\int U^2-\int g^2`$ modulo the power constraint, with a quadratic SOS multiplier. Integration preserves positive semidefinite Gram matrices. Set the other multiplier to zero and choose the admissible interpolation parameter zero. All constants are uniform by (3), including for arbitrary retained rank. The same bounded-operator argument controls the tail in the triangle inequality of Eq. (6). Thus even relaxing the Maxwell equation this way cannot create a genuine logarithmic asymptote. This argument concerns the optimum of the specified exact relaxation, not an arbitrary loose feasible upper bound or uncontrolled discretization.

## 4. The finite-window effect, calculated

One can isolate the rapid rise without fitting a logarithm. Keep just the emerging pair in the **objective** and the complete resistive ellipsoid in the constraint. This gives a tractable component of the relaxation, not the complete two-constraint computation. Complete the square in $`C_I`$. The center is in the zero mode, so the sum of the two first-order power costs can reach

```math
B_0=\tfrac14\langle E_b,Q_0^{-1}E_b\rangle ,
```

independent of $`\ell`$ here. For $`n=1`$ define $`j=1/(it+b)`$, $`u(z)=v^+ e^{-tz}`$ and the row

```math
l_t(z)=e^{-tH}\left[
 \frac{\sinh(tz)}{t}(v^+)^T+
 e^{-tz}\left(\frac{v^+-v^-}{2t}+ijv^-\right)^T
 \right].
```

This is (2) evaluated at $`H`$ with $`v^+`$ factored out. The free evanescent kernel is Hermitian and $`v^-=\overline{v^+}`$. Thus $`Q_1=\eta I+\Re(j)\,uu^\dagger`$ from the reflected part. With $`S(t)=|v^+|^2 l_t Q_1^{-1}l_t^\dagger`$, the maximum squared outgoing field at $`H`$ in this order equals $`S(t)`$ times the allocated power by Cauchy–Schwarz. The other order has the same gain.

Let $`c(t)`$ be the absolute overlap of normalized polarizations, 1 for TE and $`1/(1+2t^2)`$ for TM. Horizontal averaging of the fourth power with order intensities $`I_+,I_-`$ gives $`(I_++I_-)^2+2c^2 I_+I_-`$. Equal allocation is optimal. Hence the exact pair maximum integrated over the sample per unit horizontal length is

```math
B_0^2 S(t)^2(1+c(t)^2/2)\,
 e^{-4td}\frac{1-e^{-4tR}}{4t}.
 \tag{4}
```

The last factor tends to $`R`$, and the remaining factors are regular. The fast rise comes from reduced evanescent attenuation across the gap and sample **and** the varying direct-minus-image field across the design layer, subject to the substrate power cost. Neither integrates a scale-free tail to infinity.

For $`H=R=\pi,\ d=0.4\pi`$, metal $`\chi=-13.4+0.3i`$, TM, the [independent computation](check.py) of (4) normalized to its limiting value gives

| $`1-L/\lambda`$ | .01 | .003 | .001 | .0003 | .0001 | .00001 | .000001 |
|---|---:|---:|---:|---:|---:|---:|---:|
| normalized pair maximum | .0967 | .2694 | .4641 | .6543 | .7819 | .9248 | .9756 |

Thus nearly equal increments appear for the first few approximately equal log steps. They collapse as the gap is reduced further. [Supplementary Fig. S2](https://arxiv.org/pdf/2502.09821#page=15) shows a semilog plot over a finite range ending near the $`10^{-3}`$ decade on its small-gap side. Equation (4) illustrates how this shape is generated even in the absence of a log term. It does not reconstruct the authors' numerical solver or attribute its fine structure to one mode. The uniform certificate and (1) settle the asymptotic question independently of that illustration. The fixed lossy half-space, fixed finite heights and positive separation are essential to this argument.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
