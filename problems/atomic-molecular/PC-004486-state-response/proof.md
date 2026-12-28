# PC-004486 | Strong-loss coexistence in a multimode density-wave shell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Prediction in a specified regime.** For a degenerate red-detuned family coupled to mobile-condensate density waves the first-order transition survives at $\kappa\gg\Delta_C$ in the pair-channel shell approximation. Large loss moves it to higher pump and heats the shell. A pump ceiling can preclude ordering. The calculation below applies to a driven low-frequency theory. The statistical mechanics is exact for the stated classical projected model.

## Photon elimination with no expansion in the loss ratio

Set $\hbar=k_B=1$. For each real standing density coordinate $x_j$ of unit oscillator mass take bare squared frequency $a+p_j^2$ with $a>0$ and $p$ the radial displacement from the soft shell times its velocity. Couple to a rotating-frame photon by $g x_j(b_j+b_j^\dagger)$ with $g$ proportional to pump field. Take independent vacuum inputs,
\[
 \dot b_j=-(\kappa+i\Delta)b_j-ig x_j+\sqrt{2\kappa}\,b_{j,\mathrm{in}},
 \qquad \Delta=\Delta_C>0,\quad D=\kappa^2+\Delta^2.
\]
For $e^{-i\omega t}$ the retarded term added to the inverse atomic response and the two-sided symmetrized force spectrum are
\[
 \Sigma_R=-\frac{2g^2\Delta}{D-\omega^2-2i\kappa\omega},\qquad
 S=\frac{2g^2\kappa(D+\omega^2)}{(D-\omega^2)^2+4\kappa^2\omega^2}.
\]
They follow by solving both photon quadratures, with only $\langle b_{\rm in}(t)b^\dagger_{\rm in}(0)\rangle=\delta(t)$ nonzero. In particular $S/[-2\,{\rm Im}\Sigma_R/\omega]=(D+\omega^2)/(4\Delta)$. A static attraction alone misses this noise.

At frequencies much smaller than $\sqrt D$ use
\[
 \tau=a-2g^2\Delta/D,\quad
 \gamma=4g^2\kappa\Delta/D^2,\qquad T=D/(4\Delta).
\]
The slow equations are $\ddot x_j+\gamma\dot x_j+\partial_j U=\xi_j$ with white covariance $2\gamma T\,\delta_{ij}\delta(t-t')$. Require retained frequencies also $\ll T$, and $2g^2\Delta/D^2\ll1$ to neglect optical mass corrections. Take steady state before vanishing damping. For $g>0$ the Kramers equation has density proportional to $\exp[-(\sum_j\dot x_j^2/2+U)/T]$ by direct substitution. There is no other atomic reservoir. Even in the unexpanded linear equations an oscillatory onset is excluded for this red family since $\operatorname{Im}\Sigma_R$ is strictly negative for every positive frequency.

## Projected interaction and solution

Keep the pairwise resonant standing-wave vertex in volume $V$,
\[
 U=\tfrac12\sum_j(\tau+p_j^2)x_j^2+
 \frac{u}{4V}\left[(\sum_jx_j^2)^2-\tfrac12\sum_j x_j^4\right],\quad u>0.
\]
Indeed, spatially normalized $\sqrt2\cos(k_j\cdot r)$ have fourth moment $3/2$ and distinct squared-mode overlaps 1. A local fourth power gives pair coefficients 6 and diagonal $3/2$ before common normalization, yielding the displayed ratio. This drops nonpair resonances, takes a pump symmetry excluding cubic terms, and treats $u$ as constant across the narrow transition. It is the shell Hartree approximation with a single-mode vertex retained. It is not exact for arbitrary transverse profiles or an unrestricted continuum gas.

Take $V^{-1}\sum_j\to\nu\int_{-\Lambda}^{\Lambda}dp$, with lowest $p^2\to0$. For macroscopic mode occupation $Q=x_*^2/V$, the free energy per volume relative to constants is the maximum over $r>0$ of
\[
 {\cal F}(r,Q)= -\frac{(r-\tau)^2}{4u}+\frac{rQ}{2}-\frac{u Q^2}{8}
  +\frac{T\nu}{2}\int_{-\Lambda}^\Lambda\log(r+p^2)\,dp .
\]
To see the saddle, fix the macroscopic intensities. Completing a square on total intensity gives a Gaussian quadratic lower bound on energy for the collective term at each $r$, hence a lower bound on free energy. For the reverse bound use independent Gaussians for the remaining modes of variance $T/(r+p_j^2)$ and choose $r$ so mean total intensity is $(r-\tau)/u$. The residual square costs $O(1)$ in total for fixed $r>0$. Under these Gaussians the maximum remaining intensity divided by volume tends to zero. More formally, on bounded total intensity density extract all occupations exceeding $\epsilon V$. Their number is bounded independently of $V$, and their choices and integrations cost subextensive entropy. The remaining diagonal fourth powers divided by $V^2$ are at most $\epsilon$ times intensity density. The positive confining quartic bounds the high-intensity tail, so one can send $\epsilon$ to zero. At fixed total extracted occupation the negative diagonal term is minimized by concentrating it in one mode, preferably at minimum $p^2$. This proves the formula within the projection and tests competing multimode condensates.

With $F(Q)=\max_r{\cal F}(r,Q)$,
\[
 I(r)=\frac{2\nu T}{\sqrt r}\arctan(\Lambda/\sqrt r),\qquad
 r=\tau+uQ+uI(r), \qquad 2F'(Q)=r-uQ/2 .
\]
The unique saddle is positive even at $Q=0$ since $I(0^+)=\infty$. Thus no continuous ordering is possible. Ordered extrema satisfy $Q=2r/u,\ \tau=-r-uI(r)$. The latter curve has a unique maximum at $-uI'=1$, because $I''>0$. The larger root is the minimum. At its birth $F'(Q)$ is nonnegative everywhere, so this minimum costs more than $Q=0$. At large negative $\tau$ it wins, since the ordered and disordered energies behave respectively as $-\tau^2/(2u)$ and $-\tau^2/(4u)$. The difference increases strictly with $\tau$ by $(r_o-r_d)/(2u)>0$. There is exactly one coexistence pump determined by equal free energies.

## Observable scale and limitations

Set $\rho=(\pi\nu uT)^{2/3}$ and $L=\Lambda/\sqrt\rho$. In units $x=r/\rho,\ q=uQ/\rho,\ t=\tau/\rho$ the integral term in $u{\cal F}/\rho^2$ is $[L\log(1+x/L^2)+2\sqrt x\arctan(L/\sqrt x)]/\pi$ up to a constant. The script solves for $t_*(L)$, the jump and both masses. The pump criterion is
\[
 g_*^2=D[a-\rho t_*(L)]/(2\Delta).
\]
If the accessible interval ends below this value the projected steady state remains disordered. At fixed $g$ the static shift vanishes as $\kappa^{-2}$, whereas $T$ grows as $\kappa^2$. A high-loss window can use a dilute mode density and weak nonlinearities such that $\rho\ll\Lambda^2\ll D$, $a\ll D$, and $Q$ and the total shell variance are small compared with the density reservoir in the chosen coordinate units. The thermalization time must fit the experiment. The theory cannot decide what replaces this window if heating destroys the BEC, modes have different effective temperatures, or other resonant vertices dominate.

For example at $L=20$ the numerical coexistence point is $t_*=-1.998996$, with $x_d=0.200798$, $x_o=1.059100$ and jump $q=2.118200$. As $L$ increases to $10^7$ the corresponding values approach $-2.030810,0.200800,1.059121,2.118242$. The illustrative choice $\Delta=a=1,\nu=10^{-6},u=10^{-3},\Lambda=0.2$ gives $g_*=21.22667$ at $\kappa=30$ and $70.74170$ at $\kappa=100$.
