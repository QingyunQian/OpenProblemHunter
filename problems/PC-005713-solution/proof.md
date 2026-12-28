# Partial result for an isotropic three-channel square well at matching radius one

Freeze the eliminated open logarithmic derivative at r = 1. Moving the matching point through free space conjugates it by the free transfer matrix through a fractional linear map. That map itself depends on the energy, so freezing before and after propagation need not commute. For example in a scalar open channel after distance d the result is (Y cos kd − k sin kd)/(cos kd + Y sin(kd)/k).

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8993#issuecomment-8102539786) reports a radius scan keeping the true exterior parameters. The box still passed around r = 10 and failed around 10.5. At 20 the S error was about 0.044 and the elastic error about 9.9%, above 0.005 and 1%. These are sampled checks. The certificate below applies only at 1.

## A nonreactive atom–rotor benchmark

I use a specified model pair. Take a structureless spin-zero atom and an effective doublet rotor with $`N=1`$, spin $`S=1/2`$, and one spin $`I=1/2`$. Use a conserved rotation manifold, isotropic relative motion and incident $`s`$ wave. Take equal effective spin Zeeman slopes, negligible rotational Zeeman term, and spin rotation induced only during a close collision. These simplifying choices make the near-threshold problem soluble. All matrices below are potentials of the model, with no fitted input for Mg + NH.

Use the range $`a`$ as unit length, $`\hbar^2/(2\mu a^2)`$ as unit energy ($`\mu`$ is the reduced mass), and field variable $`b`$ equal to the Zeeman shift in these units. The projection $`m_N+m_S+m_I=1`$ selects the three states

```math
|1,+,-\rangle,\quad |1,-,+\rangle,\quad |0,+,+\rangle .
```

The asymptotic channels 1 and 2 are the difference and sum of the first two divided by $`\sqrt2`$, and 3 is the last state. Fix that order and those phases throughout. The outer Hamiltonian apart from the radial kinetic term is

```math
A(\mathbf S\cdot\mathbf I-1/4)+b(S_z+I_z)
   =\operatorname{diag}(-A,0,b),\qquad A=.01.
```

Inside $`0<r<1`$ add $`-D+c\mathbf N\cdot\mathbf S`$ with

```math
D=(\pi/2)^2+.4,\qquad
 R=\mathbf N\cdot\mathbf S=\frac12\begin{pmatrix}0&1&-1\\1&0&1\\-1&1&0\end{pmatrix}
```

in the asymptotic frame. Higher rotational states and other partial waves have zero matrix element to this block. At energy $`0<E<b`$ the first two channels are open. Use regular reduced radial amplitudes at zero. All short-range dynamics takes place in one constant adiabatic sector. With $`T=(D+E)1-\operatorname{diag}(-A,0,b)-cR`$,

```math
F(r)=\frac{\sin(r\sqrt T)}{\sqrt T},\qquad
 Y=F'(1)F(1)^{-1}=f(T),\qquad f(t)=\sqrt t\cot\sqrt t.
```

Diagonalizing $`T`$ gives the exact eigenchannel propagation. The change of frame at the well edge is a constant orthogonal rotation of both values and derivatives. Thus the angular basis, propagation and matching have no mesh extrapolation or angular cutoff error in this model.

## Open matching and a resonance convention

Write $`U=Y_{oo}`$, $`v=Y_{o3}`$, $`d=Y_{33}+\sqrt{b-E}`$. Impose the decaying tail in channel 3 exactly at $`1^+`$. Its logarithmic derivative there is $`-\sqrt{b-E}`$, so the two-channel matrix is

```math
L=U-vv^T/d.
```

The exterior open momenta are $`K=\operatorname{diag}(\sqrt{E+A},\sqrt E)`$, $`P=e^{-iK}`$. Matching the flux-normalized incoming minus outgoing waves gives

```math
S=P[1+2i\sqrt K(L-iK)^{-1}\sqrt K]P.
```

For numerical work one can equally use the open block of $`M^{-1}`$, where $`M=Y+\operatorname{diag}(-i k_1,-i k_2,\sqrt{b-E})`$ and $`k_j=K_{jj}`$. This removes the apparent singularity at $`d=0`$. The checks also propagate the unreduced first-order system in the original product basis by a $`6\times6`$ matrix exponential.

Let $`C=U-iK`$ and $`g=d-v^TC^{-1}v=x-iw`$. Use $`S_{\rm bg}`$ obtained by putting $`L=U`$ and define center and full width in the field scan by the peak and FWHM of $`\|S-S_{\rm bg}\|_F^2`$. This separates the rank-one resonance from its interfering background. Individual channel peaks can be displaced by interference. Block inversion gives

```math
S-S_{\rm bg}=2i\, zz^T/g,\qquad
 z=P\sqrt K C^{-1}v,\qquad
 w=z^\dagger z,\qquad
 \|S-S_{\rm bg}\|_F^2=4w^2/(x^2+w^2).
```

Here $`\operatorname{Im}C^{-1}=C^{-\dagger}KC^{-1}`$. The center solves $`x=0`$ and the two half points solve $`x=\mp w`$, without the approximation of constant width. The coupling is nonzero for $`c>0`$ in the range used below since $`f`$ is strictly decreasing and the closed subspace fails to reduce $`T`$.

The roots are isolated and unique in $`E+.0001\le b\le .2`$ for $`.001\le E\le .004`$, $`.01\le c\le .08`$. The following estimates also apply when any fractions of $`A,b,c`$ between zero and one are retained in the well (for zero retained $`c`$, the three roots coincide and there is no line). The spectrum of $`T`$ lies between $`2.587`$ and $`3`$. Hence $`-.29< f(T)<-.06`$ as form bounds and $`\|C^{-1}\|<1/.06`$. For derivative estimates use

```math
f(t)=1-2\sum_{j\ge1}\frac{t}{j^2\pi^2-t}.
```

On this interval $`\|Df\|\le |f'(3)|<.60`$ and $`\|D^2 f\|\le 4\sum_j j^2\pi^2/(j^2\pi^2-3)^3<.14`$ by differentiating resolvents. For the second sum use $`\sum j^{-4}=\pi^4/90`$. Switching on the off-block entries of $`T`$ changes it by at most $`.08/\sqrt2`$. Thus $`\|v\|<.034`$, and $`\|U'\|,\|v'\|<.008`$ for the field derivative by comparison with the block diagonal problem. Also $`Y'_{33}\ge0`$ since the negative resolvent derivative acts on a negative semidefinite perturbation. Consequently $`d'>1.1`$ and $`|(v^TC^{-1}v)'|<.015`$, so all three root functions increase. At the lower end $`T\ge2.78`$ and $`d<-.13`$, while at the upper end $`d>.15`$. The correction has modulus below $`.020`$. These bounds suffice for the brackets and signs.

## A field–energy range with uniform tolerances

Fix $`c=.02`$, $`(E_0,b_0)=(.002,.05)`$ and freeze **only** $`L`$ at $`L_0=L(E_0,b_0)`$, recomputing all exterior quantities. The reduction from three channels to two has zero truncation error since the closed solution is purely decaying and decoupled for all $`r>1`$. In a propagation code it therefore passes any positive tail-error tolerance, even if one first propagates the full constant exterior sector out to a later matching point and transports the resulting boundary condition back. Dropping the third row and column of $`Y`$ without the Schur term would change the answer.

At the reference point the calculation gives

```math
L_0\simeq\begin{pmatrix}-.21590756&.00625906\\.00625906&-.21045792\end{pmatrix},
 \quad d_0\simeq .03649709,\quad v_0\simeq(-.00542418,.00541825)^T .
```

One can reproduce these enclosures within $`10^{-7}`$ simply by dividing the matrix power series for $`\cos\sqrt T`$ by that for $`\sin(\sqrt T)/\sqrt T`$ through degree 14, with the tails bounded by geometric majorants at $`\|T\|\le3`$. The latter matrix has smallest eigenvalue above $`.56`$.

Take tolerances $`.005`$ on the spectral norm of the $`S`$ difference, $`1\%`$ relative on both elastic cross sections, $`10\%`$ relative on both inelastic ones. Cross sections are $`\pi a^2|\delta_{ij}-S_{ij}|^2/k_j^2`$ for incident channel $`j`$. All tests hold simultaneously on

```math
.0017\le E\le .0023,\qquad .049\le b\le .051 .
```


Here are details to bound even the intervals between sample points. Put $`e=.0003,h=.001`$. The matrix displacement has norm at most $`e+h`$. Along the segment from the reference, $`\|T-D1\|<.08`$, so linearization with scalar derivative $`f'(D)`$ has increment error at most $`.14(.08)(e+h)<.000020=:r_*`$ by the second derivative estimate above. Thus

```math
\|\Delta U\|\le .60e+r_*,\qquad
 |\Delta U_{12}|,\|\Delta v\|\le r_*,\qquad
 |\Delta d|\le .60(e+h)+.0031=.00388.
```

The $`.0031`$ bounds the change of the exterior decay constant by rationalizing the square-root difference. Therefore $`d\ge.03261`$ and

```math
\|\Delta L\|\le .60e+r_*+
 \frac{.0154r_*+.00767^2(.00388)/.03649}{.03261}<.000402.
```

For $`|\Delta L_{12}|`$ the corresponding bound with no $`.60e`$, $`.011`$ in place of $`.0154`$, and $`.00543`$ in place of $`.00767`$ is $`.000123`$. Both $`L,L_0\le-.205\,1`$, hence both outgoing inverses have norm at most $`1/.205`$. The resolvent identity bounds $`\|\Delta S\|`$ by $`2(.111)(.000402)/.205^2<.00213`$ and each diagonal error by $`2k_j(.000402)/.205^2`$.

For the elastic amplitudes the reference diagonal-only matrix would give $`2\sin(k_j+\arctan(k_j/|(L_0)_{jj}|))`$. The off-diagonal coupling changes each amplitude by at most $`2k_j(.00626)^2/.205^3`$, by scalar Schur inversion. Thus even after subtracting the diagonal error bound the exact magnitudes exceed $`1.05,.44`$ in channels 1 and 2. Squaring gives the required relative tolerances. For channel change the frozen-to-exact cross-section ratio is

```math
\left|\frac{(L_0)_{12}}{L_{12}}\right|^2
 \left|\frac{\det(L-iK)}{\det(L_0-iK)}\right|^2 .
```

It lies between $`(1\pm .000123/.006259)^{-2}(1\mp .000402/.205)^4`$ with the two sign choices (bound the singular values in the determinant ratio). Both are inside $`[.9,1.1]`$.

## The larger range and the missing resonance

For any other tolerance the displayed two-by-two expressions give a pointwise test without radial propagation. The checker computes sample boundaries at three fixed energies by bracketing a zero of the largest normalized discrepancy minus one on either side of $`b_0`$. At $`.0015,.002,.0025`$ they are approximately $`(.045708,.058274)`$, $`(.046096,.058153)`$ and $`(.046489,.058078)`$ respectively. These are numerical crossings. The smaller box above has the uniform guarantee. On its $`21\times21`$ sample grid the observed maximal errors are about $`.00103`$, $`.185\%`$ and $`2.45\%`$.

For the resonance require center displacement at most $`.1`$ true widths and width error at most $`10\%`$, including detection. At $`E=.002`$ the true center is $`.0377122142`$ and the width is $`.0000504266`$. The norm error there is essentially two. In this model the open thresholds have equal zero field slope. After freezing, *all* field dependence of the open $`S`$ at fixed $`E`$ is gone. The resonance test therefore fails on scans covering that line, whatever the reference. There is no such line inside the certified box, since $`x-w`$ is already positive at $`.049`$ throughout it (use $`d>.0326`$ and $`\|v\|<.0077`$). Retaining the closed degree of freedom can matter even where no closed channel propagates to the detector. There is no model-independent energy or field window from channel count alone.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
