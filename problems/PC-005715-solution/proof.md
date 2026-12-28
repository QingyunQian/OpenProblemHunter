# Partial three-state MQDT benchmark with two hyperfine energy conventions

Keep the same exterior and physical energy in both calculations. The table removes A(S·I − 1/4) inside. Removing A S·I alone leaves −A/4 inside, equivalently increasing the interior depth D by A/4 without moving the thresholds. A global energy shift would act outside too. The two approximations therefore differ physically.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8997#issuecomment-8102869228) supplied the alternate convention and numerical rerun. At E = 0.002 the shifts for c = 0.01, 0.02, 0.08 are about +33, +8.4, +0.60 true widths. The middle case has about −99.8% inelastic rate error at the true centre.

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

## What is transformed

Use a common pair of scalar reference solutions in all three channels at $`r=1`$. Choose $`(f_{\rm ref},f'_{\rm ref})=(1,0)`$ and $`(g_{\rm ref},g'_{\rm ref})=(0,1)`$ at that radius. Continue with the appropriate exterior channel equations. In the convention $`F\propto f_{\rm ref}-g_{\rm ref}K^{\rm sr}`$, with a right normalization matrix, $`K^{\rm sr}=-Y`$. These reference data are channel independent even for closed channels, so rotation of the reaction matrix is exactly orthogonal conjugation. In the short-range problem use

```math
T_{HZG}=(D+E)1-\operatorname{diag}(-HA,0,Zb)-GcR,\qquad 0\le H,Z,G\le1 .
```

Compute $`-\operatorname{diag}(f(t_i))`$ in its adiabatic basis ($`t_i`$ are the three eigenvalues), then conjugate by the overlap with the full hyperfine–Zeeman basis. This gives $`-f(T_{HZG})`$. The exact answer is $`111`$, the basic frame approximation $`001`$ discards both short-range hyperfine and Zeeman terms and keeps spin rotation, and one can also test partial deficiencies in spin rotation. The scalar shift $`-A/4`$ belongs to the hyperfine term. All models retain the *same* total energy zero and *all* asymptotic terms. No open matrix is frozen here. In particular the closed matching and its field dependence survive in each approximation.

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

## Changes of rates and line parameters

Take incident channel 2. In units $`\pi\hbar a/\mu`$ the inelastic and elastic rates are $`r_i=|\delta_{i2}-S_{i2}|^2/k_2`$ for $`i=1,2`$. The formulas above give their dependence on all omitted terms at any point in the scan. **Signed errors** below are approximate divided by exact minus one, with center shifts divided by the true FWHM. At $`E=.002,c=.02`$ the exact line center and width are $`.0377122142`$ and $`.0000504266`$. At the true center $`(r_1,r_2)=(20.1447,12.6077)`$, and at $`b=.06`$ they are $`(.0056874,5.6711)`$.

| retained $`(H,Z,G)`$ | center shift | width error | inelastic at $`.06`$ | elastic at $`.06`$ | inelastic at true center | elastic at true center |
|---|---:|---:|---:|---:|---:|---:|
| $`(0,1,1)`$ | −.00841 | .02551 | .03904 | .00000738 | −.01224 | −.05281 |
| $`(1,0,1)`$ | 161.46 | .34521 | .16404 | −.00351 | −.99987 | −.54396 |
| $`(0,0,1)`$ | 161.44 | .37952 | .20943 | −.00350 | −.99986 | −.54396 |
| $`(1,1,.9)`$ | .2660 | −.18633 | −.20175 | .00050 | −.31239 | .37912 |
| $`(.999,.999,.999)`$ | .1295 | −.00168 | −.00203 | .000004 | −.07063 | .25537 |

For example require center shift below $`.1`$ widths, width error below $`5\%`$, and relative rate errors below $`6\%`$ at both specified fields. Only removing the whole shifted term passes by direct measurement in this table. The alternate convention fails. None passes the sufficient certificates. For the shifted omission the centre bound is about 290 widths for a measured 0.0084, and the review finds about 1.7 even for 99.9% retention, above the 0.1 target. The checker additionally reports maximum absolute rate differences on a fixed 51-field grid plus 41 fields resolving the physical line, because relative tolerances near interference zeros can be misleading.

For $`001`$ at $`E=.002`$ one obtains the following trend as spin–rotation mixing grows.

| $`c`$ | true width | center shift | width error | inelastic error at $`.06`$ | elastic error at $`.06`$ |
|---|---:|---:|---:|---:|---:|
| .01 | .00001289 | 632.85 | .3800 | .1286 | −.00090 |
| .02 | .00005043 | 161.44 | .3795 | .2094 | −.00350 |
| .04 | .00019267 | 41.87 | .3780 | .3432 | −.01318 |
| .08 | .00070119 | 11.11 | .3727 | .5011 | −.04437 |

See [output.txt](output.txt) for the corresponding energy variation over $`.001,.002,.004`$. As $`c\to0`$ with $`G>0`$ fixed, $`v`$ is linear to leading order in $`Gc`$ with nonzero coefficient by the divided differences of $`f`$. Thus $`w`$ and the line width scale as $`(Gc)^2`$ by the simple-root formula. In contrast the uncoupled crossing solves

```math
\sqrt{b-E}+ f(D+E-Zb)=0.
```

Dropping $`Z`$ therefore makes a finite shift even as $`c\to0`$, whereas $`H`$ enters the center through mixing. This explains the very different sensitivities to the two omitted terms, and why stronger mixing can reduce the shift in units of width while worsening off-line rates. Setting $`G=0`$ loses all inelastic scattering and the line entirely.

## Error conditions before doing the full propagation

There is also a conservative test based solely on the approximation and the size of the omitted terms. Use

```math
\epsilon=.60\left(\max((1-H)A,(1-Z)b)+(1-G)c\right).
```

Then $`\|\Delta Y\|\le\epsilon`$ by the derivative bound and $`\|R\|=1`$. With tildes for approximations, if $`m=\|\tilde M^{-1}\|\epsilon<1`$, one has

```math
|S_{i2}-\tilde S_{i2}|\le
 t_i=\frac{2\sqrt{k_i k_2}\|\tilde M^{-1}\|^2\epsilon}{1-m}.
```

Writing $`p_i=|\delta_{i2}-\tilde S_{i2}|`$, the absolute rate error is at most $`(2p_i+t_i)t_i/k_2`$. If $`p_i>t_i`$, relative error is at most $`(2p_i+t_i)t_i/(p_i-t_i)^2`$. This test follows from the full outgoing inverse, so there is no spurious blowup at a zero of $`d`$ alone.

For a line test use $`J=1/.06`$ and $`V=.034`$. The resolvent identity gives $`|\Delta g|\le\epsilon(1+VJ)^2`$. At each approximate half point evaluate

```math
B_\pm=\sqrt2\,\epsilon(1+VJ)^2,
```

and use $`B_0=\epsilon(1+VJ)^2`$ at the approximate center. The exact root functions have slope above one, so these are displacement bounds by the mean-value theorem. The width error is bounded by $`B_-+B_+`$. To test tolerances as fractions of the true width use $`\tilde W-B_--B_+`$ for its lower bound if positive. A failed sufficient test can be refined using the exact scalar equations. These conditions are potential dependent, particularly through the closed-channel detuning and outgoing inverse.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
