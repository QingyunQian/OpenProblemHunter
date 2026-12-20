# PC-4211 · A localized pressure estimate on an isotropic patch

Replacement for [the revised argument, §§2–3](https://github.com/QingyunQian/OpenProblemHunter/blob/2e2c0f5d0d2d2f4cae024ec9c30288f4197bd9eb/problems/PC-004211-local-frame-rmhd/proof.md).

**Issue.** A transverse width of order $\mu$ does not justify bounding the frame variation by $C R_\parallel\|\nabla E\|$ when $R_\parallel\ll\mu$. For instance the solenoidal field $B=(0,a\sin(x/\mu),V)$ rotates by order $a/V$ across that transverse distance for $a/V$ small, independently of $R_\parallel$. Also a fixed-axis Fourier multiplier does not invert a moving nonintegrable pair of derivatives. Here is a replacement statement for the pressure force that avoids both steps.

Use the smooth compact radial unit-mass filter of radius $C_G\mu$ $G_\mu(x)=\mu^{-3}G(x/\mu)$, on Euclidean space or a periodic box large enough for the patches. Write $Z^\pm=G_\mu*z^\pm$, $w^\pm=z^\pm-Z^\pm$, $d=d_\mu$, $u=u_*$, $b=d/V$. Here $\ell$ is the target scale, $u$ its velocity scale, $d$ the amplitude bound at the filter scale and $V$ the guide-field scale. Here $\ell$ is the target scale, $u$ its velocity scale, $d$ the amplitude bound at the filter scale and $V$ the guide-field scale. On a ball of radius $(4+2C_G)\mu$ assume for each sign
$$
|w|\le Cd,\quad |\nabla w|\le Cu/\ell,\quad
|\nabla Z|\le Cd/\mu,\quad |\partial_{e_3}w|\le Cbu/\ell,
\quad |B_\mu|\asymp V,\quad b\ll1,\quad \ell d\le\mu u.
$$
The derivative bound is on the physical vector. For frame components include the derivative of the frame, bounded by $Cbd/\mu$ in a smooth directional chart. These assumptions are imposed over a larger domain than the original narrow patch.

Let $n=e_3(0)$, $\chi$ supported within the large ball and equal to one up to radius $(2+C_G)\mu$, with derivative $O(1/\mu)$. Use axes with third direction $n$. Define $T_{ij}=\chi w_i^+w_j^-$ and the scalar potential
$$
P=(-\Delta_\perp)^{-1}\partial_\alpha\partial_\beta T_{\alpha\beta}
$$
for transverse indices in these fixed axes, with transverse constant mode removed. Interpret the inverse by its bounded composite multiplier. For $\pi=(1-G_\mu*)p_{\rm tot}$, in volume-normalized $L^2$ on the inner ball of radius $\mu$,
$$
\|\nabla\pi-\nabla_\perp P\|_{\rm rms}
+\|e_3(x)\cdot\nabla\pi\|_{\rm rms}
\le C\left(d^2/\mu+bdu/\ell\right).
$$
The first term compares three-vectors, with the transverse force embedded in the fixed plane. In the moving-frame equations multiply the force by $E(x)^T$. This avoids defining a curved-plane Poisson inversion.

**Proof.** The high-pass Newton kernel $K=(1-G_\mu*) (-\Delta)^{-1}$ is compactly supported in radius $C_G\mu$ by the spherical mean property, with $\|\nabla K\|_1\le C\mu$ by scaling. In the periodic case periodize the compact kernel, since a spatial constant makes no contribution to its derivative. The exact Poisson source on the large ball is $\partial_i z^+_j\,\partial_j z^-_i$. Its resolved-resolved term costs $Cd^2/\mu$ after applying $\nabla K$. By solenoidality each cross source can be written as $\nabla\cdot((w^\mp\cdot\nabla)Z^\pm)$. Insert $\chi$ **inside** that divergence, which leaves the output unchanged on the inner ball by support. The global multiplier $\nabla K\nabla\cdot$ has bounded $L^2$ norm, and the localized input has norm at most $C\mu^{3/2}d^2/\mu$.

For the remaining term insert $\chi$ inside the two derivatives, giving $\nabla K\partial_i\partial_j T_{ij}$. Replacing $K$ by the unfiltered inverse Laplacian costs $C\mu^{3/2}d^2/\mu$ in $L^2$, since $\sup_k |k||\widehat G(\mu k)|\lesssim1/\mu$. Each multiplier with a longitudinal tensor index then costs at most $\|\partial_n T_{ij}\|_2$. For transverse indices the longitudinal gradient and the difference of transverse gradients cost at most $C\|\partial_n T\|_2$ by $|k_3||k_\perp|^2/|k|^2\le |k_3|$ and $|k_\perp| k_3^2/|k|^2\le |k_3|/2$ (zero modes set to zero). In the enlarged ball $|e_3-n|\le Cb$ and
$$
\|\partial_n T\|_2\lesssim\mu^{3/2}(d^2/\mu+bdu/\ell).
$$
This includes differentiating the cutoff. Restrict to the inner ball and divide by its square-root volume. Finally $\|\nabla_\perp P\|_{\rm rms}\lesssim d^2/\mu+du/\ell$ by the same multiplier bound with one derivative left on $T$. Multiplication by the angle $Cb$ gives the local parallel estimate. This proves the claim.

A closure using only the measured moving transverse components inside $T_{\alpha\beta}$ is possible under the same chart bounds. In fixed coordinates replace $w$ by $(1-e_3e_3^T)w$ before taking transverse components. The discarded fixed-transverse vector is $O(bd)$ with derivative $O(bu/\ell+bd/\mu)$. Applying the last gradient estimate to the difference tensor preserves the error bound.

The normalized error is $O(\gamma_\mu+\epsilon(d/u)^2)$ as in the intended ordering. Keep $|B_\mu(x)|$ in the transport term. The stated assumptions alone do not supply the extra anisotropic derivative bound on the resolved magnitude used for the constant-speed replacement in §2.2. The trajectory-dependent time-frame and forcing terms should be estimated separately. The original six tests passed a remote replay. They do not verify the missing geometric step or this replacement lemma.

## From the force to the moving equations

This replaces the earlier localization, far-field lemma and curved Poisson closure. All pressure estimates here use the same concentric balls. In particular $R_\parallel=R_\perp=\mu$ for the reported norm. There is no contribution from the exterior of the enlarged ball to the high-pass gradient. The fixed-plane multiplier for the replacement force acts on the cut-off tensor on all of space, so its nonlocal part is already in the Plancherel estimate. Its value can depend on the cut-off only within the error proved above, by comparing both choices to the physical pressure. No small factor beyond $O(b)$ is used for the variation of the frame.

Use $z^\pm=u_{\rm fluid}\pm B$ in velocity units and solenoidal forcing, with equal diffusivities. Put $U_\mu=(Z^++Z^-)/2$, $B_\mu=(Z^+-Z^-)/2$, $D=\partial_t+U_\mu\cdot\nabla$, $e=B_\mu/|B_\mu|$ and let $E$ be a smooth orthonormal frame with third column $e$. Write $v^\pm=E^Tw^\pm$. In addition to the stated pressure hypotheses assume
$$
 |DE|\le Cd/\mu,\quad |\nabla E|\le Cb/\mu,\quad
 |\nabla\cdot\tau^\pm|\le Cd^2/\mu,
 \qquad \tau^\pm=G_\mu*(z^\pm\otimes z^\mp)-Z^\pm\otimes Z^\mp.
$$
The first is a material time bound in the chosen frame gauge. It suffices to have $|DB_\mu|\lesssim Vd/\mu$ in a directional chart with bounded derivatives on the unit sphere. The stress bound follows, for instance, from increments bounded by $Cd$ on the filter support, by differentiating the centered convolution. Assume the high-pass forcing and diffusion jointly have rms at most $\zeta u^2/\ell$.

Subtracting the filtered Elsässer equation gives the exact transport derivative $(D\mp B_\mu\cdot\nabla+w^\mp\cdot\nabla)w^\pm$ equal to
$$
 -\nabla\pi-(w^\mp\cdot\nabla)Z^\pm+\nabla\cdot\tau^\pm+f^\pm_{\rm hi}+\nu\Delta w^\pm .
$$
Write $w^\pm=Ev^\pm$ and multiply by $E^T$. The three terms from differentiating the frame cost at most $C(d/\mu+Vb/\mu+db/\mu)d$. The shear costs $Cd^2/\mu$. Removing the longitudinal nonlinear derivative costs at most $Cd(bu/\ell+bd/\mu)$, since $\partial_e$ acts on both factors in $E^Tw$. With $F=\nabla_\perp P$ in the fixed plane, the result on the inner ball is
$$
 (D\mp |B_\mu|\partial_e + \sum_{\alpha=1}^2 v^\mp_\alpha \partial_{e_\alpha})v^\pm
 =-E^TF+\mathcal R^\pm,\qquad
 \|\mathcal R^\pm\|_{\rm rms}\lesssim
 [\ell d^2/(\mu u^2)+ (u/V)(d/u)^2+\zeta]\,u^2/\ell.
$$
The third force component is itself at most this error by the angle estimate. Incompressibility gives $|\sum_{\alpha=1}^2\partial_{e_\alpha}v^\pm_\alpha|\lesssim bu/\ell+bd/\mu$. The local speed and propagation direction remain variable. The force computation uses the enlarged patch, so these statements estimate a leading equation with specified resolved coefficients and surrounding data, not autonomous dynamics from data on the inner ball alone.

## The requested Delta frame

Set $\mu=\Delta$ throughout and keep **all** of $w_\Delta$. With $d/u\lesssim(\Delta/\ell)^h$, $0<h<1/2$, $\epsilon=u/V\to0$, $1\ll\Delta/\ell\ll\epsilon^{-1/(2h)}$ and $\zeta=o(1)$, both displayed residual terms vanish under the patch assumptions. This works even when $d_\Delta/u$ diverges. The earlier blanket obstruction in Sections 2.1 and 4 is withdrawn. For a separate finer scale $s<\Delta$, evolving just $w_s$ in the coarse frame while omitting $(Z_s^\mp-Z_\Delta^\mp)\cdot\nabla w_s^\pm$ is a different approximation. Its naive normalized bound is of order $d_\Delta/u$ and need not be small. This does not obstruct the retained-field equation, nor is an upper bound a lower bound on actual sweeping.


## Parallel ordering and the sense of control

The derivatives are directional derivatives in a local orthonormal frame, with no requirement of a commuting coordinate basis. The imposed parallel bound corresponds to a derivative ratio at most $O(b)$ on the enlarged patch when the transverse derivative scale is $u/\ell$. A sufficient stronger ordering on the physical high pass is $\|\partial_e w\|_\infty\lesssim u^2/(V\ell)$ for $d\ge u$, i.e. a parallel length at least of order $\ell V/u$ for fluctuations of amplitude $u$. Slower variations of a component of amplitude $d$ must respect the same derivative budget in this stronger ordering. The angle error across the entire patch is still $O(b)$.

The reference norm for the estimate is $u^2/\ell$, with $\gamma_\mu=\ell d^2/(\mu u^2)$ and $\epsilon=u/V$. For relative control against each retained term separately assume their individual rms norms are at least $c u^2/\ell$ (for example, a nondegenerate balanced patch). Dividing the estimate by each gives a vanishing ratio. Without lower bounds there can be cancellations or a zero field of one sign and only absolute control at that scale is claimed. Require also $\Delta\ll L$ and nonvanishing filtered field over the space-time patches used. No assertion about how frequently turbulent realizations satisfy the hypotheses is needed.

For an independent algebra check, set $a=|k_\perp|^2$, $z=k_3$, $t=a+z^2$. For transverse input projected onto the transverse wave direction twice, the squared gradient difference including its longitudinal part has symbol $(az^4+z^2a^2)/t^2=z^2a/t\le z^2$. At $a=0$ both transverse-source gradients vanish. The integer test in multiplier.py checks this and the separate bounds. The proof above applies to arbitrary real wave vectors.
