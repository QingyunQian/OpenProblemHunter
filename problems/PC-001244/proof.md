# Vacancy reconstruction with absolute occupancy and a calibrated slow lift

Markers can set the lattice frame. For a source-free lattice at constant site density the lab markers can be stationary. Their velocity relative to the atom-average frame would require the unknown total atomic flux, so it supplies no independent signal here.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9779#issuecomment-8113065997) discusses the limitation and motivates this revision.

The eigenspectrum result in [Lee et al.](https://arxiv.org/abs/2609.31240) supplies a useful fast **rate**. There is still a missing direction. Below are sufficient experiments, rank tests for other combinations and a nonuniqueness construction even with a known thermodynamic metric.

## Variables and frame

Let $x^0$ be the column of atomic fractions per site, $s=\mathbf1^T x^0=1-x_{\rm Va}^0$, $y=x^0/s$, $u=\delta x$. To linear order the signals are
$$
 h=\mathbf1^T u=-\delta x_{\rm Va},\qquad
 \delta y=(I-y\mathbf1^T)u/s,\qquad u=s\delta y+y h .
$$
An atomic percentage profile alone has rank $c-1$. One absolute occupancy or calibrated vacancy signal completes it. Work in a homogeneous single phase at fixed temperature, with spatially constant linear coefficients, no net site source on the measurement time scale and calibrated strain/site density. In lattice coordinates, flux per unit site density is $j=-D\nabla u$, and $\partial_t u=D\nabla^2u$. Choose a nonzero grating wave number $k$ under periodic or reflecting conditions, or Fourier analyze small diffusion steps (use their gradients to avoid constant tails). Its real amplitude $U$ satisfies $\dot U=-k^2DU$.

Use lattice markers only for registration and frame conversion. The independent additional measurement is absolute occupancy or a calibrated vacancy signal.

## Reconstruction and identification tests

Prepare the $c-1$ weak composition waves $b_i=e_i-e_c$, and a small vacancy supersaturation wave in direction $y$ at fixed atomic ratios. Choose amplitudes well below the limiting concentrations, including the vacancy fraction. A pulsed patterned vacancy preparation requires an interval after thermalization but before equilibration at sinks. Calibrate the actual initial columns $B$ rather than assuming perfect selectivity. Read all atomic ratios and the absolute occupancy signal. Then
$$
 D=-\dot U(0)B^{-1}/k^2
   =-\log(U(t)B^{-1})/(k^2t).
$$
Here $U$ has these experiments as columns. The principal matrix logarithm is valid for stable Onsager diffusion $D=LH$ with positive thermodynamic Hessian $H$ and symmetric positive mobility $L$, since $D$ is similar to a positive symmetric matrix. This also handles degeneracies. The recoverable object at a multiple rate is the eigenspace, without a preferred basis inside it. Diagonalize to obtain the physical directions in $x$ and project them back into each measured channel. An alternative is to regress measured lattice flux against full-rank imposed gradients.

For fewer preparations concatenate all observed **full** $U(t)$ as $X$ and their $-\dot U(t)/k^2$ as $Y$. With multiple $k$ divide columnwise. The answer is $D=YX^+$ for full row rank. With exact continuous observations the accessible space is
$$
 {\cal R}=\operatorname{span}\{B,DB,\ldots,D^{c-1}B\}.
$$
This follows by Taylor expansion and Cayley–Hamilton. A single wave exciting every simple mode suffices if the vectors remain distinguishable. For rank deficiency only $D|_{\cal R}$ is fixed without more information. Even at known $H$, in coordinates $H^{1/2}u$ the generator is symmetric and the orthogonal complement of the measured invariant space can carry an arbitrary positive symmetric block. An individual entry $D_{ij}$ is identified if it annihilates all allowed perturbations of that block.

More generally for calibrated linear outputs $C$ and input columns $B$, exponential fitting in $k^2t$ returns the rates for which $CP_\lambda B\ne0$ and the corresponding residue matrices, where $P_\lambda$ are spectral projectors. For rank-one modes each residue factors into a visible direction and an input row. This does not in general fix the hidden coordinate. An exact test with additional known constraints is to solve
$$
 C D^m B=M_m\quad (0\le m<2c)
$$
with $M_m$ the observed derivatives in scaled time with signs removed, imposing any known tracer rate, metric and flux rows. Two candidates matching these moments match all higher ones by the characteristic polynomial of their block direct sum. Hence an entry is identified exactly when constant over these admissible solutions. Incorporate linear flux outputs as rows proportional to $w^TD$ and use each candidate's own rows. With full $B$ a simpler constructive test is to stack $C,CD,\ldots,CD^{c-1}$, obtained from the moments by multiplying by a right inverse of $B$. If this has full column rank, left-invert against the stack shifted by one power. These tests also explain why nominally redundant vacancy measurements can improve conditioning.

## What survives after the fast mode is gone?

If only the equilibrated slow subspace is excited, write $U=Tz$, with $z$ the $c-1$ independent measured atomic-ratio perturbations and $T$ their calibrated lift including the equilibrium vacancy response. An exact invariant lift satisfies $DT=TD_s$. Two independent ternary couples, e.g. opposite A–C and B–C exchanges, determine $D_s$ by the same matrix logarithm. For slow-mode bookkeeping alone in the dilute approximation neglecting vacancy variation, $T=s[e_1-e_3,e_2-e_3]$. For $D_s=\left(\begin{smallmatrix}a&b\\d&e\end{smallmatrix}\right)$ the rates are
$$
 (a+e\pm\sqrt{(a-e)^2+4bd})/2 ,
$$
and lifted directions are $T(b,\lambda-a)^T$ when nonzero, using the other row's null vector otherwise.

Let $n^TT=0$ and choose $r$ with $n^Tr=1$. In basis $[T,r]$ the family
$$
 \begin{pmatrix}D_s&z_*\\0&\lambda_f\end{pmatrix}
$$
has the same slow data for every column $z_*$. It also has the same tracer fast rate $\lambda_f$, if supplied. With real distinct positive rates every member admits some positive thermodynamic metric by diagonalization. Marker data solely on the same invariant slow waves also agree. Thus even knowing the fast rate leaves $c-1$ numbers in general. If $H$ is independently known, self-adjointness in that metric instead fixes the missing direction $H^{-1}n$ and
$$
 D=[T,H^{-1}n]\,\operatorname{diag}(D_s,\lambda_f)\,[T,H^{-1}n]^{-1}.
$$
A directly measured fast direction works equally well. A vacancy tracer fixes $\lambda_f$ only to the order justified in the dilute limit. Atomic self-tracers do not generically measure the distinct-particle Onsager cross terms. Any substitution of those tracers requires a transport closure.

## Conditioning in the dilute limit

The lift with zero column sums can be used for approximate slow-mode bookkeeping only. Write the calibrated lift as $T=sE+y b^T$ with $E=[e_i-e_c]_{i<c}$ and $b^T=\mathbf1^TT$. Normalize the annihilator by $y^T n=1$. Then $E^Tn=-b/s$, so
$$
 n=\mathbf1-(I-\mathbf1 y^T)(b_1,\ldots,b_{c-1},0)^T/s.
$$
For an ideal solution in thermal units, $H=\mathrm{diag}(1/x_i)+\mathbf1\mathbf1^T/v$, $v=x_{\rm Va}$, and $M=H^{-1}=\mathrm{diag}(x)-xx^T$. Thus $M\mathbf1=v x$, regardless of mobility. Setting b to zero imposes the composition direction. Errors of order v in b can rotate the true fast line by order one.

Here is an explicit accuracy requirement. For the calibration above, use Euclidean operator norms and put $F=Mn$ and $e=\|M\|\|\Delta n\|+\|\Delta M\|(\|n\|+\|\Delta n\|)$. When $e<\|F\|$, the sine of the angle error is at most $e/(\|F\|-e)$ by projection transverse to F. It suffices to require $e\le\epsilon\|F\|/(1+\epsilon)$. If $\|F\|$ scales as v and the composition stays in the interior, a conservative specification is absolute errors $O(\epsilon v)$ on b and M, with constants from this test. A less conservative Hessian check follows from $\widehat F-F=\widehat H^{-1}(\Delta n-\Delta H F)$. It suffices to bound $\|\widehat H^{-1}\|(\|\Delta n\|/\|F\|+\|\Delta H\|)$ by $\epsilon/(1+\epsilon)$, using compatible units. A small relative error in the large vacancy stiffness alone is insufficient. The direction-to-matrix inversion must also be well conditioned.

Measure b by fitting calibrated absolute occupancy perturbations against independent ratio perturbations in the slow window, testing invariance at several times and wave numbers. Absolute site counts and atom counts in the same calibrated material volume, with strain correction and known reference vacancy fraction, give occupancy. Determine H independently from derivatives of atom-minus-vacancy chemical potentials with respect to the site fractions in that phase, or the corresponding calibrated equilibrium susceptibility with vacancy exchange. If these inputs are unavailable at the above accuracy the metric route is uncalibrated. A direct early transient is preferable.

Finally, a sink-clamped quasistationary reduction need **not** be the invariant lift. In composition/occupancy blocks $(A,B_1;C_1,E)$, eliminating the fast flux balance gives $A-B_1E^{-1}C_1$ for zero fast flux. Clamping occupancy to a prescribed composition law gives a different closure. Neither alone recovers the transient blocks. If a sink law adds $-SU$, use two distinct wave numbers with the same local $S$ and subtract the measured generators to isolate $D$. A spatially nonlocal unknown sink is not covered.

In practice use early frames $k^2\lambda_f t\lesssim1$ and a separate late window $k^2\lambda_s t\sim1$. Noise magnification in the regression obeys $\|\widehat D-D\|\le(\|\delta Y\|+\|D\|\|\delta X\|)/\sigma_{\min}(\widehat X)$ for full row rank. Losing the fast transient can destroy experimental identifiability long before exact mathematical rank is lost.
