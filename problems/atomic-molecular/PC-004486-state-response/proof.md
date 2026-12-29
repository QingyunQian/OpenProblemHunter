# PC-4486 · Conditional strong-loss mapping to a thermal Brazovskii shell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4486) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11933#issuecomment-8173079369) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/538f84324f6993e47cfe7438eb88aaacca9411d9/problems/atomic-molecular/PC-004486-state-response)

**Conditional reduction.** For a degenerate red-detuned family coupled to mobile-condensate density waves the first-order transition survives at $\kappa\gg\Delta_C$ in the pair-channel shell approximation. Large loss moves it to higher pump and heats the shell. A pump ceiling can preclude ordering. The calculation below applies to a driven low-frequency theory. The statistical mechanics is exact for the stated classical projected model.

## Photon elimination with no expansion in the loss ratio

Set $\hbar=k_B=1$. For each real standing density coordinate $x_j$ of unit oscillator mass take bare squared frequency $a+p_j^2$ with $a>0$ and $p$ the radial displacement from the soft shell times its velocity. Couple to a rotating-frame photon by $g x_j(b_j+b_j^\dagger)$ with $g$ proportional to pump field. Take independent vacuum inputs,
$$
 \dot b_j=-(\kappa+i\Delta)b_j-ig x_j+\sqrt{2\kappa}\,b_{j,\mathrm{in}},
 \qquad \Delta=\Delta_C>0,\quad D=\kappa^2+\Delta^2.
$$
For $e^{-i\omega t}$ the retarded term added to the inverse atomic response and the two-sided symmetrized force spectrum are
$$
 \Sigma_R=-\frac{2g^2\Delta}{D-\omega^2-2i\kappa\omega},\qquad
 S=\frac{2g^2\kappa(D+\omega^2)}{(D-\omega^2)^2+4\kappa^2\omega^2}.
$$
They follow by solving both photon quadratures, with only $\langle b_{\rm in}(t)b^\dagger_{\rm in}(0)\rangle=\delta(t)$ nonzero. In particular $S/[-2\,{\rm Im}\Sigma_R/\omega]=(D+\omega^2)/(4\Delta)$. A static attraction alone misses this noise.

At frequencies much smaller than $\sqrt D$ use
$$
 \tau=a-2g^2\Delta/D,\quad
 \gamma=4g^2\kappa\Delta/D^2,\qquad T=D/(4\Delta).
$$
The slow equations are $\ddot x_j+\gamma\dot x_j+\partial_j U=\xi_j$ with white covariance $2\gamma T\,\delta_{ij}\delta(t-t')$. Require retained frequencies also $\ll T$, and $2g^2\Delta/D^2\ll1$ to neglect optical mass corrections. Take steady state before vanishing damping. For $g>0$ the Kramers equation has density proportional to $\exp[-(\sum_j\dot x_j^2/2+U)/T]$ by direct substitution. There is no other atomic reservoir. Even in the unexpanded linear equations an oscillatory onset is excluded for this red family since $\operatorname{Im}\Sigma_R$ is strictly negative for every positive frequency.


## Which multimode families have a common bath?

Let the interaction be $x^T C(b+b^\dagger)$ with a real rectangular overlap matrix $C$. Suppose common photon detuning and linewidth and white vacuum inputs with identity covariance. Eliminating the linear Gaussian field replaces $g^2$ in each scalar optical kernel by $M=CC^T$. Thus the static shift is $-2\Delta M/D$, the friction matrix is $G=4\kappa\Delta M/D^2$ and the low-frequency force covariance is $2TG$. This is a matrix fluctuation-dissipation relation even with nonorthogonal overlaps. If $M$ is positive definite on the retained shell every momentum is damped. The scalar coexistence calculation below additionally assumes $M=g^2 I$ on that shell or equivalent common shifts after diagonalization.

For example, orthogonal standing waves over a uniformly weighted patch, sampled by matching density modes with equal normalization and pump overlaps, give $C$ proportional to an isometry on the density subspace. Independent loss channels for an orthogonal optical basis with mode-independent mirror transmission give identity vacuum covariance, preserved by a unitary rotation. This is an idealized multimode realization. Finite cloud weighting can break the isometry. Near degeneracy alone does not ensure it. The spread in the induced squared-frequency shifts should be small against the coexistence scale $\rho$ below for a scalar shell to be plausible. With distinct photon parameters each column contributes a rank-one friction $G_j$ and noise $2T_jG_j$ with $T_j=(\kappa_j^2+\Delta_j^2)/(4\Delta_j)$. A common temperature needs $\sum_j(T_j-T)G_j=0$ in the absence of other baths. At large loss even detuning differences small compared with $\kappa$ may be significant compared with $\Delta$.

## Strong-loss quartic caveat

S. A. Brazovskii, *Phase transition of an isotropic system to a nonuniform state*, Sov. Phys. JETP 41, 85 (1975), and [Hohenberg and Swift, Eq. (2.14)](https://arxiv.org/pdf/patt-sol/9501004#page=6) for the universal Hartree result. The low-frequency temperature is the known cavity result of [Dalla Torre et al.](https://arxiv.org/abs/1210.3623). The strong-loss quartic vertex is discussed in [Gopalakrishnan, Lev and Goldbart, Sec. VIII.1, Eq. (76)](https://arxiv.org/pdf/1007.0922#page=21).

The model is defined after projection to linear atom–photon coupling, conservative atomic nonlinearities and a common classical Markov bath. Gaussian elimination with source linear in $x$ produces a quadratic influence functional. In response fields $\hat x$ the remaining dynamics has a term linear in $\hat x$ multiplying the deterministic equations and a noise term proportional to $T\hat x^T G\hat x$. There is no bare $x^2$ modulation of this covariance. That alone would be insufficient, since the cited caveat is a *generated* vertex with two classical and two quantum legs ($ccqq$).

A stronger check is available here. With momentum $v$ the dissipative Fokker–Planck operator is $\partial_v\cdot G(vP+T\partial_v P)$. It annihilates the Gibbs density before any shell fluctuation is integrated out, and the Hamiltonian drift preserves it too. Marginalizing any subset of variables therefore gives its equilibrium potential of mean force exactly. A coarse-grained dynamical action can generate noise vertices, memory and companion drift terms, but they cannot independently reverse the equal-time free-energy comparison computed from that same stationary law. Even momentum noise with covariance $2T G(x)$ and matched friction $G(x)v$ still annihilates that density by the same derivative. This argument does not set a generic loop amplitude to zero. It excludes an independent nonequilibrium change to stationary weights under the imposed fluctuation-dissipation relation. The frequency-dependent ratio above explains why the argument cannot be applied to the unprojected nonlinear cavity without further estimates. Density-dependent photon scattering and quantum corrections may escape it.

## Competing damping and the order of limits

At the bare threshold $2g^2\Delta/D=a$, optical friction is $2a\kappa/D\simeq2a/\kappa$. At coexistence replace $a$ by $a-\rho t_*$. For an extra scalar atomic bath with rate $\gamma_a$ and temperature $T_a$, summing independent white noise spectra would instead give

$$
T_{\rm mix}=\frac{\gamma T+\gamma_a T_a}{\gamma+\gamma_a}.
$$

This temperature is generally pump dependent. Neglect of the extra channel requires both $\gamma_a/\gamma\ll1$ and $\gamma_a T_a/(\gamma T)\ll1$. Even a cold fixed background rate eventually competes when $\kappa$ grows at bounded static shift. Isolation here retains conservative collisions while neglecting irreversible transfer to other atomic modes on the retained modes' equilibration time. This requires a lifetime measurement. The observational window must exceed the actual mixing time, potentially much longer than inverse damping near coexistence, and fit inside the condensate lifetime. No such hierarchy is established here for a particular experimental cavity.

## Projected interaction and solution

Keep the pairwise resonant standing-wave vertex in volume $V$,
$$
 U=\tfrac12\sum_j(\tau+p_j^2)x_j^2+
 \frac{u}{4V}\left[(\sum_jx_j^2)^2-\tfrac12\sum_j x_j^4\right],\quad u>0.
$$
Indeed, spatially normalized $\sqrt2\cos(k_j\cdot r)$ have fourth moment $3/2$ and distinct squared-mode overlaps 1. A local fourth power gives pair coefficients 6 and diagonal $3/2$ before common normalization, yielding the displayed ratio. This drops nonpair resonances, takes a pump symmetry excluding cubic terms, and treats $u$ as constant across the narrow transition. It is the shell Hartree approximation with a single-mode vertex retained. It is not exact for arbitrary transverse profiles or an unrestricted continuum gas.

Take $V^{-1}\sum_j\to\nu\int_{-\Lambda}^{\Lambda}dp$, with lowest $p^2\to0$. For macroscopic mode occupation $Q=x_*^2/V$, the free energy per volume relative to constants is the maximum over $r>0$ of
$$
 {\cal F}(r,Q)= -\frac{(r-\tau)^2}{4u}+\frac{rQ}{2}-\frac{u Q^2}{8}
  +\frac{T\nu}{2}\int_{-\Lambda}^\Lambda\log(r+p^2)\,dp .
$$
To see the saddle, fix the macroscopic intensities. Completing a square on total intensity gives a Gaussian quadratic lower bound on energy for the collective term at each $r$, hence a lower bound on free energy. For the reverse bound use independent Gaussians for the remaining modes of variance $T/(r+p_j^2)$ and choose $r$ so mean total intensity is $(r-\tau)/u$. The residual square costs $O(1)$ in total for fixed $r>0$. Under these Gaussians the maximum remaining intensity divided by volume tends to zero. More formally, on bounded total intensity density extract all occupations exceeding $\epsilon V$. Their number is bounded independently of $V$, and their choices and integrations cost subextensive entropy. The remaining diagonal fourth powers divided by $V^2$ are at most $\epsilon$ times intensity density. The positive confining quartic bounds the high-intensity tail, so one can send $\epsilon$ to zero. At fixed total extracted occupation the negative diagonal term is minimized by concentrating it in one mode, preferably at minimum $p^2$. This proves the formula within the projection and tests competing multimode condensates.

With $F(Q)=\max_r{\cal F}(r,Q)$,
$$
 I(r)=\frac{2\nu T}{\sqrt r}\arctan(\Lambda/\sqrt r),\qquad
 r=\tau+uQ+uI(r), \qquad 2F'(Q)=r-uQ/2 .
$$
The unique saddle is positive even at $Q=0$ since $I(0^+)=\infty$. Thus no continuous ordering is possible. Ordered extrema satisfy $Q=2r/u,\ \tau=-r-uI(r)$. The latter curve has a unique maximum at $-uI'=1$, because $I''>0$. The larger root is the minimum. At its birth $F'(Q)$ is nonnegative everywhere, so this minimum costs more than $Q=0$. At large negative $\tau$ it wins, since the ordered and disordered energies behave respectively as $-\tau^2/(2u)$ and $-\tau^2/(4u)$. The difference increases strictly with $\tau$ by $(r_o-r_d)/(2u)>0$. There is exactly one coexistence pump determined by equal free energies.

## Observable scale and limitations

Set $\rho=(\pi\nu uT)^{2/3}$ and $L=\Lambda/\sqrt\rho$. In units $x=r/\rho,\ q=uQ/\rho,\ t=\tau/\rho$ the integral term in $u{\cal F}/\rho^2$ is $[L\log(1+x/L^2)+2\sqrt x\arctan(L/\sqrt x)]/\pi$ up to a constant. The script solves for $t_*(L)$, the jump and both masses. The pump criterion is
$$
 g_*^2=D[a-\rho t_*(L)]/(2\Delta).
$$
If the accessible interval ends below this value the projected steady state remains disordered. At fixed $g$ the static shift vanishes as $\kappa^{-2}$, whereas $T$ grows as $\kappa^2$. A high-loss window can use a dilute mode density and weak nonlinearities such that $\rho\ll\Lambda^2\ll D$, $a\ll D$, and $Q$ and the total shell variance are small compared with the density reservoir in the chosen coordinate units. The thermalization time must fit the experiment. The theory cannot decide what replaces this window if heating destroys the BEC, modes have different effective temperatures, or other resonant vertices dominate.

In the wide-shell limit $uI/\rho\to1/\sqrt{x}$, giving $t=x_d-1/\sqrt{x_d}=-x_o-1/\sqrt{x_o}$ and $q_o=2x_o$. The transition, both masses and jump are the **standard universal Brazovskii Hartree numbers in this normalization**. The transition constant $-2.03$ appears in Hohenberg and Swift, Eq. (2.14). The contribution here is the conditional mapping of full loss-ratio response and noise to those equations and the finite-bandwidth pump test.

For example at $L=20$ the numerical coexistence point is $t_*=-1.998996$, with $x_d=0.200798$, $x_o=1.059100$ and jump $q=2.118200$. As $L$ increases to $10^7$ the corresponding values approach $-2.030810,0.200800,1.059121,2.118242$. The illustrative choice $\Delta=a=1,\nu=10^{-6},u=10^{-3},\Lambda=0.2$ gives $g_*=21.22667$ at $\kappa=30$ and $70.74170$ at $\kappa=100$.


## Scope of the conclusion

A conditional multimode mapping and finite-bandwidth pump test. No independent nonequilibrium quartic correction can change the exact projected Gibbs marginal. The microscopic strong-loss vertex, competing atomic damping, condensate depletion and other instabilities remain open.

[Sources and reproduction](README.md)
