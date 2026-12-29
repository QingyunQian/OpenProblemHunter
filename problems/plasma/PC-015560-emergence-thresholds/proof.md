# Can post-axis emergence supply the imposed field decrease?

## Which decrease is being tested?

**Continued emergence can supply either type of normal-field decrease. It need not supply either.** The controls are the post-axis displacement relative to the vertical scale of the transverse field and the fraction of the *whole source's normal flux* in the part that continues to rise. A round rising tube and a narrow emerging core produce quite different maps at the same total decrease. The calculations below are exact local ideal MHD solutions across a horizontal measuring plane, with no imposed photospheric electric field. I compare the resulting boundary changes to the drivers of two eruptive simulations. Satisfying a driver amplitude and footprint alone does not imply a coronal eruption.

Use one polarity, or equivalently half the unsigned vertical flux in these balanced examples. Compare at and after passage of the **original tube axis**, at fixed geometric height. [Aulanier, Section 4.5](https://lesia.obspm.fr/perso/guillaume-aulanier/Review_2014_InitiatingDriving_Eruptions.pdf) asks specifically about this mechanism. Submergence, resistive destruction and motions of the optical-depth surface are excluded here.

## A direct emergence calculation

In cylindrical coordinates about a horizontal axis parallel to $x$, let $s=z-h$, $h=Ut$ with $U>0$, $r=\sqrt{y^2+s^2}$. In a uniform-density incompressible atmosphere take velocity $U\hat z$, axial field $B_x(r)$ and azimuthal field $g(r)$, with transverse components $(-s,y)g(r)/r$ along $(y,z)$. For example $B_x=B_c e^{-r^2/R^2}$ gives a twisted core. Choose the gas pressure by
\[
 p+B^2/(2\mu_0)=p_0-\rho g_\odot z+
 \int_r^\infty {g(r')^2\over\mu_0 r'}\,dr'.
\]
The field is solenoidal and translates by ideal induction. The total-pressure gradient balances inward tension $-g^2\hat r/(\mu_0 r)$ and gravity, so momentum is satisfied at every height. Choose $p_0$ large enough in the patch. This is the local limit of a tube carried by a broad upflow. It can be made a finite-width upflow with distant return flow by smoothly tapering the tube fields to zero before changing the vertical velocity with $y$ outside their support. Such vertical shear has zero convective acceleration. The untapered formulas use an infinite horizontal cross section per unit axial length.

Pick the transverse cut of the reference bipolar profile at axis passage, with unimportant sign and field normalization suppressed,
\[
 g(r)=e^{-(r-0.8)^2/\sigma_y^2}-e^{-(r+0.8)^2/\sigma_y^2}.
\]
The later photospheric normal field and its one-polarity flux are predicted, not set as boundary values:
\[
 B_z(y,h)={y\over\sqrt{y^2+h^2}}g(\sqrt{y^2+h^2}),\qquad
 \Phi(h)=\int_h^\infty g(r)\,dr,\qquad \Phi(0)=\sigma_y\sqrt\pi\operatorname{erf}(0.8/\sigma_y).
\]
For $\sigma_y=2$ or 1 this decrease extends through the polarity, because $g(r)/r$ decreases. In fact its log derivative is $-2r/\sigma_y^2+c\coth(cr)-1/r$, $c=1.6/\sigma_y^2$, negative using $\coth u-1/u<u/3$ for $u>0$ (expand $(1+u^2/3)\sinh u-u\cosh u$). The reversal of the trend at axis passage is automatic since the profile depends on $h^2$. For a Gaussian axial twist profile $g(r)\propto r e^{-r^2/H^2}$ the reduction is exactly uniform across the source, $B_z(y,h)/B_z(y,0)=e^{-h^2/H^2}$. **A 30% decrease requires $h/H=0.5972$.** This reproduces the broad spatial driver and total reduction reported for the early global model in the [later comparison](https://arxiv.org/pdf/1005.4669).

## Localized emergence in three dimensions

A second exact family permits a finite axial envelope, strong shear and an embedded narrow rising component. Use magnetic field in velocity units $b=B/\sqrt{\mu_0\rho}$. For *any* smooth divergence-free translated field $b(x,y,s)$ one exact solution is
\[
 v=U\hat z+b,\qquad p/\rho+|b|^2/2=P_0-g_\odot z.
\]
Indeed $\partial_t b+v\cdot\nabla b=b\cdot\nabla v$ and $\partial_t v+v\cdot\nabla v=b\cdot\nabla b$. The additional flow along the field supplies the centripetal acceleration. It cancels from the electric field. This family is Alfvénically aligned in the moving frame. It is an existence and sensitivity calculation for coherent emergence, without a buoyancy or convective onset model.

Take $q(x,y)=e^{-x^2}g(y)$ with the odd extension of $g$, an even mask $0\le w(y)\le1$ specifying the core's share of the initial normal field, $D(s)=e^{-s^2/H^2}$, and $J(x,y)=\int_y^\infty q(x,Y)w(Y)\,dY$. Use
\[
 b_x=B_c e^{-(y^2+s^2)/R^2},\quad b_y=J D'(s),\quad
 b_z=q[1-w+wD(s)].
\]
Here $B_c$ also uses velocity units. The divergence vanishes since $J_y=-qw$. The axis $y=s=0$ is a field line. Near it $b_y$ has negative slope in $s$, $b_z$ positive slope in $y$, giving twisted field around an axial guide. The complementary $q(1-w)$ is a vertical envelope that does not disappear. The ideal vertical flux transport at the plane is $\partial_t b_z=U\partial_y b_y$, so the normal-field decline is supplied by upward transport of horizontal field. This avoids singular horizontal convergence at the inversion line.

Define the available flux fraction and fractional loss by
\[
 p_w={\int_0^\infty g(y)w(y)\,dy\over\int_0^\infty g(y)\,dy},\qquad
 F(h)=p_w(1-e^{-h^2/H^2}).
\]
A requested fraction $F_*$ is reached at finite rise **if and only if** $p_w>F_*$ and the axis rises at least $H\sqrt{-\ln(1-F_*/p_w)}$. The decline footprint above any local fractional threshold $d>0$ is the set $w(y)\ge d/(1-D(-h))$ intersected with the source aperture. For a segment of length $L_x$ multiply that set's width by $L_x$. For example the mask
\[
 w(y)=\tfrac14[1+\tanh((W-y)/0.1)][1+\tanh((W+y)/0.1)]
\]
has half-maximum full width approximately $2W$ for $W\ge0.5$, with soft shoulders. In the central plateau the drop is approximately $1-e^{-h^2/H^2}$. This supplies the same spatial footprint as the published strip at $W=0.5$. Changing $W$ tests the area requirement independently of height.

## Quantitative comparison and a normalization check

[Amari et al.](https://arxiv.org/pdf/1005.4669) report about 30% in the earlier broad case and about 6% in the strongly sheared strip case. Their Eqs. 3–4 specify $\sigma_x=1$, $\sigma_y=2$, center offset 0.8, $W=0.5$, shoulder parameter 0.1, rate 0.01 and time 800 to approximately 838. Thus the prescribed *map* at disruption is $q(1-0.38w)$. The localized solution reproduces that map point for point at $h/H=0.6914$. Its time profile differs from their linear ramp.

There is an important numerical distinction. Integrating their printed map over the whole bipolar source gives $p_w=0.0561209$ and a decrease of **2.133%**, not 6%. Integrating on the finite box of half-width 20 instead of the line makes negligible difference at these Gaussian widths. The axial factor cancels. The 6% headline and the literal smooth mask and printed widths cannot all represent the same whole-source fraction at this time. To avoid guessing which convention or input produced the quoted value, here are both comparisons and a width sensitivity test.

|Cross-line width $\sigma_y$|Available in $W=0.5$ mask|Whole-source drop at 38% core decline|Half-width needed for 6% at same local decline|Rise $h/H$ needed for 6% with original mask|
|---:|---:|---:|---:|---:|
|2|5.612%|2.133%|0.872|impossible|
|1|15.247%|5.794%|0.510|0.707|

The second row illustrates a more concentrated source. It is not a claim that the simulation used different widths. For the printed source and at most complete loss weighted by that mask, the quoted 6% cannot be supplied. At a 38% local decrease the required width is about 1.74 times the printed one. A source with a larger fraction of its flux near the inversion line can meet both benchmarks approximately at once. For example a core of half-width 0.5 at $\sigma_y=1$ and $h/H=0.7$ gives 5.91%.

By contrast, the round tube with $\sigma_y=2$ reaches 6% and 30% at $h=0.525$ and 1.260 in reference length units. At those heights only 5.59% and 5.59%, respectively, of its **lost** flux is weighted by the narrow mask. For $\sigma_y=1$ the heights are 0.310 and 0.739 and the shares are 13.93% and 14.21%. This is a broad decrease even at the smaller total loss. The script tests these fluxes by both radial and horizontal quadrature and checks the three-dimensional momentum, induction and divergence residuals at representative points.

## Relevance to the Sun

The calculation separates a sufficient photospheric supply from a sufficient eruption condition. With uniform rescaling of a fixed normal field by a factor $c$, the open-field energy scales as $c^2$ by linearity of the corresponding potential problem, so a 30% reduction leaves 49% of its initial value. In the strip experiment the authors compared a semi-open energy with the actual coronal energy. Neither the current-carrying coronal energy nor helicity injection is fixed by a normal-field movie. The Alfvénic calculation matches the prescribed normal-field footprint, without asserting an identical horizontal electric field, identical coronal stress or an identical instability.

The [3D jet calculation](https://arxiv.org/pdf/2505.21155) finds large fractional variations in a local selection while the flux undergoing cancellation is much smaller relative to the full box. The [nonuniform-twist calculation](https://arxiv.org/pdf/2610.11983) quotes approximately 10% of the inner bipole. Such numbers must be multiplied by the local-to-whole source fraction before comparison. At 10% local loss that fraction would have to reach 60% for a global 6% decrease. Neither local percentage by itself isolates passage of the original axis.

A direct test in a stratified calculation is to follow the original axis and its signed velocity relative to the measuring plane, measure the fraction of initial flux in the emerging core, and integrate both terms in $\partial_t B_z=\nabla_h\cdot(v_z B_h-v_h B_z)$ along with the nonideal residual. In the exact solutions the field-parallel pieces cancel and the drop must track the rise. Stalling below the plane, a small rise, a strongly anchored envelope or reconnection producing a *different* coronal rope would defeat this identification. The local solutions establish feasibility and a quantitative failure criterion in a controlled MHD regime. They give no frequency of such rises in the solar population.
