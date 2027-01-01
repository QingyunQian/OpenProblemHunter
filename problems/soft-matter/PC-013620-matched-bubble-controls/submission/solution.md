# PC-13620 · A rank obstruction to varying bubble kinetics at matched AMB+ coexistence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Effect of bubble coalescence on the active microphase coexistence boundary](https://openrsi.foundation/openrsi-physics/commons/p/PC-013620/)

**Partial result**

With the cutoff and box scaled consistently there are only three shape controls. At full rank of a specified three-by-three response matrix every local path fixing both binodals and both tensions preserves the dimensionless bubble-rate ratio and the normalized transition. On the symmetric deterministic slice the two tensions already fix the activity ratio and interfacial energy scale.

The rank and slopes are measurable hypotheses. The sign on a singular or only density-normalized path has not been measured. Deterministic interfacial coefficients are distinguished from renormalized stochastic ones.

## Remove a redundant direction

Use $l=\sqrt{K/a}$ and $t_0=K/a^2$. Keep the field normalization and transform space-time white noise with amplitude $l^{-1}t_0^{-1/2}$. Substitution into the stated conservation law gives unit coefficients of the passive local and square-gradient terms, with only
$$
z=(\lambda/K,\zeta/K,D/K)
$$
as dimensionless parameters. This is exact in a regularized model if box, cutoff, observation and preparation protocols are held fixed in scaled units. In a fixed physical grid there is another variable, the cutoff divided by $l$.

Both tensions have units $al=\sqrt{aK}=:s$ in the curvature or capillary convention. Write them as $s b(z),s c(z)$, $b<0<c$, and write the binodals as $V(z),L(z)$. For the pair radius law of the source $\beta$ has units length cubed per time. A bubble diffusion coefficient $\widetilde D_b/R^\alpha$ gives $\widetilde D_b$ units length to power $2+\alpha$ per time. Hence
$$
Q=\widetilde D_b(2R_0)^{1-\alpha}/\beta
$$
is invariant for a consistently scaled reference radius. Comparing unscaled fitted prefactors can generate an apparent sweep even at constant $z$.

For differentiable observables form the matrix
$$
J=\partial_z(V,L,\log(-b/c)).
$$
Every exactly matched path obeys $J\dot z=0$ and $\dot{\log s}=-\dot{\log c}$. If $J$ has rank three the inverse function theorem fixes $z$ locally. The one remaining dimensional freedom changes only units and cannot vary $Q$ or $H=(\phi_{BL}-V)/(L-V)$. At constant rank two take a null vector $w$ as the tangent. If $\nabla Q\cdot w\ne0$ the actual test is the sign of
$$
dH/dQ=(\nabla H\cdot w)/(\nabla Q\cdot w).
$$
The constant rank hypothesis ensures integrability into a local level set. With only density normalization there is no unique direction. Unless the two gradients are parallel one can add either sign of a direction orthogonal to $\nabla Q$ to reverse the apparent slope at fixed first-order increase of $Q$.

## A solvable calibration limit

Set $\zeta=2\lambda$ and use the deterministic thin-interface limit with vapor inside. The increasing planar profile is $\phi_0=\tanh(x/\sqrt{2K/a})$ with endpoints $\pm1$. Let $I=\int(\phi_0')^2 dx=(2\sqrt2/3)\sqrt{a/K}$. For small curvature $k=1/R$ the zero-normal-current equation integrated through the interface gives to first order
$$
a(\phi^3-\phi)-K\phi''-K k\phi'
=\mu_V+\zeta k\int_{-\infty}^x (\phi_0')^2\,du .
$$
Indeed the planar nonlinear gradient term cancels in the current at this parameter ratio. Multiply by $\phi'$ and integrate. Endpoint shifts do not change the equal potential wells to first order. Reflection symmetry gives the nested integral $I$ after weighting by $\phi_0'$ since the field jump is two. Thus $2\mu_V=-(K+\zeta)kI$ and $\mu_L=\mu_V+\zeta kI=-(K-\zeta)kI/2$, with chemical potentials measured from planar coexistence.

The vapor-bubble outer tension defined by $-2\mu_L/k$ is $(K-\zeta)I$. For long planar corrugations each bulk harmonic extension contributes the same Dirichlet-to-Neumann factor $|q|$ to the current jump. The sum of the two boundary potentials then sets the capillary coefficient, $-(\mu_V+\mu_L)/k=KI$. Tangential interface currents due to curvature gradients have an extra power of wave number in the divergence and do not alter this leading long-wave result. Thus $b/c=1-\zeta/K$ and $sc=(2\sqrt2/3)\sqrt{aK}$. Fixing the two bare tensions pins both $\zeta/K$ and $s$, leaving only scaled noise able to change dimensionless kinetics on that slice. This conclusion does not transfer automatically to the measured binodals and tensions at nonzero noise.

## Prior work on this problem

None

## Sources

[Official statement for PC-13620](https://openrsi.foundation/openrsi-physics/commons/p/PC-013620/)

- [Bubble exchange law and rate normalization](https://arxiv.org/pdf/2410.18770)
- [Capillary tension in active phase separation](https://arxiv.org/abs/2103.15563)
