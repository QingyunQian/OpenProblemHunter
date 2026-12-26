# A projected Hessian identity at fixed complexity

The pure-model observation was already addressed in [Ros et al., supplementary Eqs. (86)–(89)](https://arxiv.org/pdf/1809.05440#page=16) by comparison of two quadratic equations. Here is a different mechanism **also giving the mixed-model result**, where there is a free radial optimization. It produces a null vector, an off-extremum identity and the slope of the isolated mode. It explains why the minimum of the edge and its preceding maximum have different behavior.

This is a derivation in the quenched replica-symmetric (RS) landscape calculation of [Kent-Dobias, Appendices A and B](https://arxiv.org/pdf/2306.12779). I use its semicircle bulk and isolated-mode saddle, and the typical gapped reference prescription. No rigorous replica limit of the underlying random point process is asserted.

## 1. The statement in replica coordinates

Use unit vectors (original vectors divided by $`\sqrt N`$), reference $`e`$, neighbor $`x_i=q e+u_i`$, and vector response $`y_i=g_i e+t_i`$ with $`u_i,t_i`$ transverse to $`e`$. Our signs for the intensive counting sources are

```math
\beta(E-\phi(x_i))-y_i\cdot(\nabla\phi(x_i)+\mu x_i)
```

where $`\phi`$ denotes energy per spin in the rescaled coordinates. Dot products are bilinear with the Fourier contours continued as usual. Let $`F=f'(1)`$, $`H=f''(1)`$ and

```math
p=\frac{2}{\mu+\sqrt{\mu^2-4H}},\qquad
 \mu=p^{-1}+Hp,\qquad \mu>2\sqrt H.
```

Work on an interior saddle of the radial optimization. This imposes $`x_i\cdot y_i=p`$ by the derivative of the bulk log determinant. In the homogeneous model one may retain the redundant radial equation before eliminating its multiplier. Below, $`\Sigma`$ denotes the intensive count evaluated on this branch, $`\Sigma_E=\beta`$. Let $`U_i,T_i`$ be the Gram duals of $`u_i,t_i`$ in the span of **all** transverse replica vectors. Thus $`U_i\cdot u_j=T_i\cdot t_j=\delta_{ij}`$ and the crossed pairings vanish. They are orthogonal to $`e`$. Write $`P=I-x_i x_i^T`$.

The candidate isolated direction and the identity are

```math
v=y_i-p U_i+\beta p T_i,\qquad
 x_i\cdot v=0,\quad e\cdot v=g_i,\qquad
 \boxed{\mathcal K(0)v=-\Sigma_q P e}.
 \tag{1}
```

Here $`\mathcal K(\lambda)`$ is the finite-dimensional Schur complement for a mode below the semicircle, defined in (4) below. $`\Sigma_q`$ is at fixed energy. On a regular lower edge $`E(q)`$ we have $`\Sigma_q=-\beta E'(q)`$. Hence **if the longitudinal response $`g_i`$ is nonzero** at the extremum there is an actual nonzero solution of the isolated-mode equation at zero, with overlap on the reference. One must also check physical normalization, as detailed below. The identity avoids squaring the resolvent equation and selecting a spurious root.

## 2. Differentiating the complexity action before the RS substitution

Use the conditional mean $`m(q)`$ and covariance kernel $`C`$ after fixing the reference energy, radial shift and vanishing transverse gradient. With $`l=f'`$, $`h=f''`$, $`a=e\cdot x`$, $`b=e\cdot x'`$, $`u=x-ae`$, $`u'=x'-be`$,

```math
C(x,x')=f(x\cdot x')-l(a)l(b)\,u\cdot u'/F-c_0(a,b).
```

Here $`C=N\operatorname{Cov}(\phi,\phi')`$. The linear subtraction comes from regression on the gradient with variance $`F`$ in these units. The scalar conditioning fixes the degree-three and degree-four values at the reference, hence $`m(a)=(4E_0+\mu_0)a^3+(-3E_0-\mu_0)a^4`$ in the mixed example, or $`E_0a^3`$ in the pure one. $`c_0`$ is their regression covariance. Its terms are replica-constant in the RS sums and disappear at zero replica number. At exponential order the reference determinant cancels against normalization on the typical gapped branch.

Define the mean field under the counting tilt

```math
\Phi(x)=m(a)-\sum_j\left[\beta C(x,x_j)+
 y_j\cdot\nabla_{x_j} C(x,x_j)\right],\qquad M=\nabla^2\Phi(x_i).
```

For these derivatives hold all source points fixed, including the copy at $`i`$. Denote $`G=\nabla\Phi(x_i)`$. The on-shell equations before symmetrizing are

```math
T_i=G+\mu x_i,\qquad
 U_i-\beta G-(M+\mu I)y_i=\Sigma_q e+\gamma x_i .
 \tag{2}
```

Indeed, at fixed Gram data the position and response volume gives half the log Gram determinant. Its derivative in each column is the dual column (the imaginary factors on the Fourier variables only give a constant determinant factor). The remaining field-dependent action is the mean source plus half the covariance of the summed source. Differentiation gives the expectation of the differentiated source under the tilt, precisely the $`G,M`$ terms displayed. The response is free, while the only constraints on a position are its overlap and norm. This gives (2) by the envelope theorem, with $`\gamma`$ immaterial. For equal imposed overlaps the conjugate per replica is the derivative of complexity per replica. Equivalently one may impose RS after the differentials and continue the Gram identities in replica number. These are the only complexity equations needed besides radial stationarity.

## 3. The two dual-column identities and the outlier pencil

Differentiating the displayed kernel, with $`g=g_i`$ and all $`q_i=q`$, gives

```math
\begin{aligned}
 P M U_i&=P[-H y_i+h(q)(\beta l(q)+g h(q))e/F],\\
 P M T_i&=P[h(q)l(q)e/F].
\end{aligned}
\tag{3}
```

For example, the Hessian of the unconditioned tilted part from replica $`j`$, with $`c=x_i\cdot x_j`$, is

```math
-(\beta h(c)+ f'''(c)x_i\cdot y_j)x_jx_j^T
 -h(c)(x_j y_j^T+y_j x_j^T).
```

Acting on $`U_i`$ or $`T_i`$ selects just replica $`i`$, then projection kills every multiple of $`x_i`$. In the gradient subtraction the differentiated transverse vector is $`(\beta l(q)+g h(q))u_j+l(q)t_j`$. One derivative hits $`l(a)`$, the other the transverse argument. Terms along $`ee^T`$ annihilate the duals. This proves (3).

On the tangent part of the distinguished span use

```math
\mathcal K(\lambda)=P\left[M+s I+s^{-1} Z\right]P,\qquad
 Z=\frac{h(q)^2}{F}ee^T,\qquad
 \mu-\lambda=s+H/s,\quad s>\sqrt H.
 \tag{4}
```

To see this form of the isolated-mode calculation, split off the orthogonal bulk. Its shifted resolvent trace per coordinate is $`1/s`$. A bulk row of the Hessian coupling to distinguished directions has covariance $`(H I-Z)/N`$ on tangents. The $`H I`$ term follows by two mixed second derivatives at each end of $`f(x\cdot x')`$. For a transverse bulk unit direction $`b_*`$ and distinguished tangent $`v_*`$, the mixed derivative of $`l(a)u`$ is $`h(q)(e\cdot v_*) b_*`$. Thus conditioning on the reference gradient subtracts $`Z`$, whereas scalar conditioning subtracts nothing from that row. The linear counting tilt shifts the mean only. The bulk block is independent of those rows by the same Gaussian derivatives. Eliminating it gives $`P[M+(\mu-\lambda)I-(HI-Z)/s]P`$. This proves (4) in the semicircle saddle. Equivalently this elimination can be done for a finite number of marked replicas before continuing the finite-rank Gram matrices. Projections of a mode correlated with the reference are symmetric in the other replicas, so only their sums are needed.

At zero, $`s=1/p`$. By (2),

```math
P(M+p^{-1}I)y_i=P(U_i-\beta T_i-Hp\,y_i-\Sigma_q e).
```

Apply $`P(M+p^{-1}I)`$ to the other two terms of $`v`$ using (3). The dual terms and the $`y_i`$ term cancel. The remaining conditional correction is $`-p g h(q)^2 P e/F`$, exactly canceled by $`p P Z v`$. This proves (1). Omitting the conditional covariance correction in (4) would spoil the identity.

## 4. Which extremum and which references?

Take a deep reference for which the typical RS reference saddle applies, with $`\mu_0>2\sqrt H`$ and nonnegative reference complexity. In the pure model $`\mu_0=-3E_0`$. On the lower edge require a smooth interior saddle with $`\beta>0`$, invertible Gram blocks, $`\mu>2\sqrt H`$, $`g\ne0`$ and

```math
D_* = v\cdot v-p^2 h(q)^2 g^2/F>0.
```

These are local, testable conditions on the saddle selected by the reference. Depth alone does not assert existence of such a local minimum. The positive normalization condition is important because the continued Gram form is bilinear. Indeed

```math
-v^T\mathcal K_\lambda(0)v=D_* /(1-Hp^2)
```

is the full squared weight including the eliminated bulk (differentiate the Schur complement). Thus the reference overlap of the normalized isolated mode is $`g\sqrt{(1-Hp^2)/D_*}`$. At the preceding cost-free slice extremum the longitudinal response can vanish and the candidate vector can be null. One cannot conclude marginality from $`E'=0`$ alone.

For a simple isolated root with the other modes positive, differentiate (1) along the edge and pair with $`v`$. Terms from varying $`v`$ vanish at the zero by symmetry. The same is true for terms from the varying Gram metric when differentiating the bilinear pencil. Comparing with differentiation of $`\mathcal K(\lambda)v_{\rm eig}=0`$ gives

```math
\lambda'(q_*)=\frac{\beta E''(q_*)g(1-Hp^2)}{D_*}.
```

At a strict quadratic minimum with negative $`g`$ this is a downward crossing as overlap increases. Thus one loses precisely one stable direction. Higher degeneracies and a closing bulk gap are outside this crossing criterion.

## 5. Reproduction and numerical branch checks

The [code](check.py) follows the zero-count equations in the coordinates of [the related peak calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/9006). Its $`r,ro`$ are the diagonal-minus-off-diagonal and off-diagonal $`u\cdot t`$ entries, $`d,do`$ the corresponding entries of $`-t\cdot t`$, $`B`$ the off-diagonal $`u\cdot u`$ and $`z=\beta`$. It then solves simultaneously for zero count and zero overlap derivative. For the spectral test it assembles $`M`$ by the Gaussian derivative formula, **without using (1)**. The basis is $`e,u_i,t_i,\sum_{j\ne i}u_j,\sum_{j\ne i}t_j`$. For transverse diagonal-minus-off-diagonal block $`D`$ and off-diagonal block $`O`$ its Gram matrix on the last four entries is

```math
\begin{pmatrix}D+O&-O\\-O&O-D\end{pmatrix}
```

since the number of other replicas continues to $`-1`$. The script linearizes the quadratic pencil $`s^2 I+sPMP+PZP`$ and takes real roots above $`\sqrt H`$. The extra radial direction contributes only zero roots. This also checks for competing roots in the reference sector.

| reference | $`q_*`$ | $`E(q_*)`$ | $`\mu`$ | $`g`$ | $`D_*`$ | crossing slope |
|---|---:|---:|---:|---:|---:|---:|
| cubic $`E_0=-1.167`$ | .677264 | −1.157674 | 3.473021 | −.056154 | .002651 | −.20413 |
| mixed $`E_0=-1.71865,\mu_0=6.1`$ | .740969 | −1.699198 | 6.016593 | −.039859 | .001828 | −.55472 |

For both choices the directly solved isolated eigenvalue vanishes to better than $`10^{-10}`$ and there is one physical root in the indicated sector. At $`q_*\pm10^{-4}`$ the eigenvalue goes from positive to negative. The [output](output.txt) compares the measured derivative with the slope identity at two finite-difference steps. These checks locate the examples on the stated branch. The cancellation in (1) is algebraic.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
