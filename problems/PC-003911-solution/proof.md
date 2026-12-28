# Conditional angle response of a prescribed two-compliance defect in a spring network

The two-variable defect calculation is completed before introducing the packing. Applying one linear response operator to the two prescribed jumps preserves their source decomposition. Thus comparing the pair measures spatial transfer only. It cannot estimate κ or the source radii from rearrangements.

The angle can change the **mixture of two shear responses**. A defect with a fixed slip tensor would give no such effect, even for a very oblique load. I give an explicit model in which the transverse compliance changes across a rearrangement. I solve the instability and the constrained jump, derive the radial profile, then test it in paired disordered packings. All predictions below concern this model. Angle by itself does not specify a material-independent kernel.

## Geometry and predicted profile

Choose axes along the initial preferred pure shear. Use

```math
E_1=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 E_2=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
 e=(c,d)^T=(\cos2\alpha,\sin2\alpha)^T .
```

The input principal extension makes angle $`\alpha`$ with that of $`E_1`$. I consider the forward sector $`|\alpha|\le45^\circ`$. For the reversed well the axes and loading direction must be specified again. The defect coordinates $`u,v`$ source these two shear components on radii $`a,b`$. Write $`\rho=\Delta v/\Delta u`$ at failure.

Here is the infinite isotropic medium prediction for $`r>\max(a,b)`$ in the absence of screening. Use 2D Lamé coefficients $`\lambda,\mu`$, $`\delta=\mu/(\lambda+2\mu)`$, and define

```math
h_R=\frac{(1-\delta)R^2}{3r^2},\qquad
 A_R=1-h_R,\qquad T_R=\delta+h_R .
```

At azimuth $`\theta`$ about the spot the jump is

```math
\begin{pmatrix}\Delta x_r\\ \Delta x_\theta\end{pmatrix}
 =\frac{\Delta u}{4\pi\mu r}
 \begin{pmatrix}
 A_a\cos2\theta+\rho A_b\sin2\theta\\
 -T_a\sin2\theta+\rho T_b\cos2\theta
 \end{pmatrix}.
```

In the large driving-system limit of the model below, $`h_*=2/(3\sqrt3)`$ and

```math
s_f=\frac{2h_*}{c+\sqrt{c^2+2\kappa h_*d^2}},\qquad
 \Delta u=\sqrt3,\qquad \rho=\kappa s_f d .
```

Here $`\kappa`$ measures the change of transverse compliance per unit longitudinal transformation. For equal radii the result is a rotation by $`\frac12\arctan\rho`$ and an amplitude change by $`\sqrt{1+\rho^2}`$ relative to a unit longitudinal jump. For unequal radii, even the **radial** lobe has an angle $`\frac12\operatorname{atan2}(\rho A_b,A_a)`$ that varies with distance. This solution still has second angular harmonics in polar components. It predicts neither arbitrary noisy shapes nor new high harmonics from misalignment alone.

## Local shear and the displacement constraint

Use a dense bonded packing with translational displacements $`x`$, positive elastic Hessian $`H`$ after clamping and $`G=H^{-1}`$. Think of the two defect coordinates $`y=(u,v)^T`$ as local internal transformation strains. All displacement and strain amplitudes can be scaled down by a common small factor using its square as the energy unit. Geometry and the contact graph are linearized. Irreversibility is confined to the defect and, in a screening control, its slaved plastic surroundings.

For a disk of radius $`R`$ about the defect center let $`z_i`$ be particle positions relative to their mean **within the disk**, $`C_R=\sum_i z_i z_i^T`$. A dipole column $`B_{Rj}`$ has particle entries $`E_j C_R^{-1} z_i/2`$ in the disk and zero outside. It has zero net force and first moment $`\sum_i B_{Rj,i} z_i^T=E_j/2`$, hence zero torque. By virtual work $`B_{Rj}^T x`$ measures the $`E_j`$ coefficient of a least-squares local affine strain. Set

```math
F=(B_{a1},B_{b2})
```

for an isolated event. The AQRD direction $`l`$ is a random displacement vector conditioned on the desired shear. Put $`w=Gl`$, $`D=l^T w`$, and choose $`F^T w=e`$. The implementation also imposes the same two shear components on **both** $`l`$ and $`w`$ at both core radii. Thus the raw input and the relaxed background have the same specified local orientation.

Advance the scalar loading coordinate $`s`$ under the constraint $`l^T x=sD`$, relaxing every displacement perpendicular to $`l`$ and following the current metastable state of $`y`$. Rescaling the projection coordinate instead to use a unit direction is immaterial. Use the energy

```math
\mathcal E=\tfrac12 x^T Hx-x^T Fy+\tfrac12 y^T F^T GFy+
 V(y),\qquad
 V=\tfrac14(u^2-1)^2+\frac{v^2}{2\chi(u)},\quad
 \chi(u)=1.3+\kappa u .
```

I use $`\kappa=1`$ and the portion $`-1.15\le u\le1.25`$, with confining ends. The quadratic counterterm defines $`V`$ as the potential **after** unconstrained elastic relaxation. It is fixed for a given environment and independent of driving angle. At $`u=-1,v=0`$ the longitudinal curvature 2 is smaller than the transverse curvature $`1/.3`$. The preferred rearrangement connects the wells along $`E_1`$.

Complete the square in $`x`$. The constrained minimizer and reduced potential, dropping $`s^2D/2`$, are

```math
x=sw+GFy-w(e^Ty)/D,\qquad
 V_s=V-s e^T y+(e^Ty)^2/(2D).
```

Consequently comparison of the two states at the **same** $`s`$ gives the full finite-packing profile

```math
\Delta x=\big[GF-we^T/D\big]\Delta y.
```

The random background $`sw`$ cancels exactly. The last term enforces $`l^T\Delta x=0`$ and should be retained when predicting the actual jump. To estimate the unconstrained spatial response from a measured jump, add $`w(e^T\Delta y)/D`$. A finite loading increment would also require separating continuous elastic motion, including changes of $`y`$ along the stable branches. Here pre- and post-event states are computed at the limiting fold, avoiding that ambiguity.

## Selection of the jump

For $`D\to\infty`$, eliminate $`v=\chi(u)sd`$. The longitudinal equation becomes

```math
u^3-u=sc+\kappa s^2d^2/2 .
```

The negative minimum disappears when the right side equals $`h_*`$. This gives the formula above, since $`u`$ then jumps from $`-1/\sqrt3`$ to $`2/\sqrt3`$ in the limit of infinitesimal overshoot.

The finite $`D`$ calculation uses $`\epsilon=1/D`$,

```math
K=1+\epsilon d^2\chi,\qquad L=(s-\epsilon c u)/K,\qquad v=\chi dL.
```

The derivative of the minimized potential in $`u`$ and its second derivative are

```math
g=u^3-u-cL-\kappa d^2 L^2/2,\qquad
 g_u=3u^2-1+\epsilon(c+\kappa d^2L)^2/K .
```

Solve $`g=g_u=0`$ on the negative branch, then take the stable positive root of $`g=0`$ at the same $`s`$. The eliminated $`v`$ direction is strictly stable. For $`\kappa=1`$, $`D=50000`$ this fold is the first loss of stability. Indeed on $`u<0`$,

```math
g_{uu}=6u-3\epsilon^2 d^2(c+d^2 L)^2/K^2<0,\qquad
 g_s=-(c+d^2 L)/K\le0 .
```

The maximum of $`g`$ there starts positive and becomes negative by $`s=1`$ since $`L\ge1/(1+1.3\epsilon)`$ then and $`c+d^2/2\ge1/2>h_*`$. The maximum is interior and decreases strictly at positive loads. The initial left minimum stays away from the confining end. At failure the effective tilt $`cL+d^2L^2/2`$ is at most $`h_*`$, decreasing with $`u`$. The positive root lies below 1.25. On unloading the positive minimum stays above .9, by the signs of $`g`$ at .9 and 1.25 and $`g_u>0`$ on that interval. Thus the event is irreversible.

| $`\alpha`$ | finite $`s_f`$ | $`\Delta u`$ | $`\rho`$ |
|---:|---:|---:|---:|
|0°|.384889|1.732034|0|
|15°|.419085|1.732035|.20952|
|30°|.546117|1.732036|.47291|
|40°|.729692|1.732037|.71856|
|45°|.877395|1.732038|.87734|

Changing the sign of $`\alpha`$ reverses $`\rho`$ exactly. For the control $`\kappa=0`$ the transverse jump vanishes at infinite $`D`$ whenever the forward fold exists. At 30 degrees its finite ratio is only $`-1.13\times10^{-5}`$. This supplies two different predictions for the same misalignment by varying an independent property of the defect.

## Radial law and plastic screening

For uniform sampling the disk columns converge in the force-density convention to $`2E_j z/(\pi R^4)`$ inside the disk. Equivalently use $`-E_j\nabla f_R/2`$ with $`f_R=2(1-|z|^2/R^2)_+/(\pi R^2)`$. The infinite-plane Kelvin tensor, up to an additive constant, is

```math
G(x)=\frac{-(1+\delta)I\log r+(1-\delta)nn^T}{4\pi\mu},
 \qquad n=x/r.
```

This follows by splitting the Fourier inverse of the elastic operator into transverse and longitudinal projectors weighted by $`1/(\mu k^2)`$ and $`1/[(\lambda+2\mu)k^2]`$. Contracting $`-\partial_kG_{ij}`$ with $`E_{jk}/2`$ gives the point response with polar coefficients $`1,\delta`$ multiplying $`n^T E n`$ and $`n_\perp^T E n`$, respectively. Convolution with $`f_R`$ outside the source is exactly $`1+(R^2/12)\Delta`$ acting on that response. To see this, the point response is biharmonic there. Its circle mean about the observation point at radius $`t`$ is its central value plus $`t^2/4`$ times its Laplacian, by the radial mean equation and harmonicity of the Laplacian. The second radial moment of $`f_R`$ is $`R^2/3`$. The vector Laplacian changes the two coefficients by $`-4(1-\delta)/r^2,+4(1-\delta)/r^2`$ before multiplication by $`R^2/12`$. This proves the claimed profile. The checker also integrates the original Kelvin convolution directly.

As a plastic screening control take a broader induced transformation of opposite sign, slaved to the spot,

```math
F=(B_{a1},B_{b2})-\eta(B_{R_s1},B_{R_s2}),\qquad R_s=7.
```

This is one specified distribution of compensating plastic strain. It has no additional unstable degree of freedom. The load has zero projected shear at $`R_s`$, preserving the core loading rule. Outside $`R_s`$ replace $`A_R,T_R`$ by $`A_R-\eta A_{R_s},T_R-\eta T_{R_s}`$. Complete cancellation $`\eta=1`$ suppresses the $`1/r`$ far field and leaves $`1/r^3`$ even for perfect alignment. Other screening laws can have quite different kernels.

More generally suppose the background, boundaries and screening give fixed linear response columns $`J_1,J_2`$ throughout an angle pair. After correcting the displacement projection and dividing by $`\Delta u`$, the half-sum of the two profiles is $`J_1`$ and the half-difference is $`\rho J_2`$. This works even with anisotropic leakage between harmonics. An independent response calibration of $`J_2`$ is needed to infer $`\rho`$ in unknown surroundings. With angle-dependent secondary events this separation can fail.

## Paired numerical experiment

I used 24 random Voronoi packings, each also restricted to a smaller nested square. Start with 3600 independent uniform sites in a square of half-side 30 and use all sites or restrict to half-side 20. The cells fill the plane locally. Each shared face transmits a unit harmonic normal bond between sites. This is a cohesive cellular packing, with translations as the only grain degrees of freedom. Delaunay triangulation gives the face neighbors and a rigid planar framework for generic sites. Clamp the convex hull and the outer two units. The checker constructs the sparse Hessian, uses $`a=2.4,b=4`$ and solves the constrained equilibria by elimination.

For each drive use the minimum-norm solution for the required projections of $`l`$ and $`Gl`$ at the three radii, plus a Gaussian vector projected into the common null space and scaled by solving the quadratic condition $`l^TGl=D`$. The same background draw serves both signs. The check verifies the imposed shears, force balance, projection and angle-pair decomposition. No isotropic homogenization is imposed on these simulations.

For each annulus fit cosine and sine of $`2\theta`$ jointly by least squares to $`r`$ times the projection-corrected jump per unit $`\Delta u`$. Let $`C_0`$ and $`S_0`$ be radial cosine and sine at alignment, $`S_o`$ the radial sine of the odd part at $`\pm30^\circ`$, and $`T_o`$ the corresponding tangential cosine. The listed uncertainties on $`S_o`$ are standard errors over packings.

|half-side|$`\eta`$|annulus|$`C_0`$|$`S_0`$|$`S_o`$|$`T_o`$|
|---:|---:|---|---:|---:|---:|---:|
|30|0|4.25–6.25|.1815|−.0016|.0780 ± .0006|.0397|
|30|0|7.5–9.5|.1724|−.0040|.0800 ± .0007|.0305|
|30|0|11–13|.1584|−.0021|.0750 ± .0007|.0231|
|20|0|4.25–6.25|.1716|−.0014|.0742 ± .0006|.0363|
|20|0|11–13|.1106|−.0018|.0570 ± .0005|.0106|
|30|1|7.5–9.5|.0235|−.0044|.0082 ± .0007|−.0094|
|30|1|11–13|.0126|−.0028|.0035 ± .0007|−.0047|

Finite boundaries change the outer bins even with the core held fixed. Distributed plastic cancellation changes both channels much more. The observed odd quadrature in the unscreened system is large compared with the aligned leakage. Discarding the AQRD reaction correction changes $`S_o`$ by at most .00047 RMS across the tested annuli and sizes. For an additional independent observation error of standard deviation .01 per Cartesian component of normalized displacement, the predicted standard deviations of the **mean** odd estimator are .00135, .00170 and .00199. These follow by multiplying each sine-fit weight by its particle radius, summing squared weights, and using independence of both signs and the 24 samples. This would matter substantially in the outer screened bin.

[The code](check.py) reports both polar projections and all annuli. The continuum calculation is a homogeneous reference. The paired packing calculation solves the discrete response of a controlled inclusion. Neither identifies the origin of every poor Eshelby fit in a different microscopic model.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
