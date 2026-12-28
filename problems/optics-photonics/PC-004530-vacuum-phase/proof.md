# PC-004530 | Unbounded vacuum phase at arbitrarily small positive loss in an axially bounded slab

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result.** For $0<\beta<1$, $b,L>0$ and **every** $p_0>0$ the supremum of $|\chi|/[\alpha L/(4\beta b)]$ is **infinite**. This concerns the unwrapped Green-function phase. Only the axial extent of the material is bounded. Each member of the construction has finite transverse size and uses a local, passive, reciprocal, anisotropic dielectric. The reference path is taken far outside each member. The construction does not truncate the electron trajectory at the two end faces of the slab. Its field acts before entry and after exit.

## Exact work form

Use rationalized units $c=\hbar=\epsilon_0=1$, $e^{-i\omega t}$, and a trajectory on the $z$ axis. At positive frequency let $F$ be the transverse components of its free-space electric field and $p$ the induced electric polarization, which we constrain to the transverse plane. With $\gamma=(1-\beta^2)^{-1/2}$,
\[
 F=\frac{e}{2\pi\beta r}\hat r\,e^{i\omega z/\beta}\, yK_1(y),\qquad
 y=\omega r/(\gamma\beta).
\]
Here $r$ is cylindrical radius. The sign of the charge is immaterial. With brackets conjugate linear in the first entry, integrating over space and positive frequencies, put
\[
 Z=\langle F,p\rangle,\qquad
 p=X(F+\mathcal G p),\qquad
 \mathcal G=(\omega^2 I+\nabla_\perp\nabla_\perp)\frac{e^{i\omega |x|}}{4\pi |x|} *
\]
where the derivatives are distributions acting on the convolution and $X$ is transverse susceptibility. This uses the full outgoing Maxwell propagator, including radiation and repeated scattering.

In the straight-line zero-temperature influence functional,
$|\chi|=|\operatorname{Re} Z|/(2\pi)$ and $-P=\operatorname{Im}Z/(2\pi)$.
One way to obtain the normalization is to contract the induced retarded field with the prescribed electron current $J$. The free current has $k_z=\omega/\beta$ outside the light cone, so free outgoing and incoming propagators coincide on it. Moving one free propagator to the other side gives $\langle J,E_{\rm sc}\rangle_\omega=i\omega\langle F,p\rangle_\omega$. Negative real work divided by $\omega$ counts the total emitted quanta, with positive-frequency Fourier measure $d\omega/\pi$. The vacuum overlap exponent is minus half this count. The conservative self-action is half the real retarded contraction with the corresponding vector potential $E_{\rm sc}/(i\omega)$ in temporal gauge. Equivalently the causal real kernel in the phase follows from the time-ordered sine integral of the imaginary Green tensor. Vacuum self terms are subtracted. This calculation includes photons radiated to infinity in the loss.

## Local material

Choose $0<l\le L$, $R_1>\max(b,l)$, $R_j=4^{j-1}R_1$, $1\le j\le N$. In $|z|<l/2$ put
\[
 X=\frac{\delta R_j}{l}\, f(r/R_j)\,h_\delta(-i\omega R_j),\qquad
 h_\delta(s)=\frac{1}{1+\delta(s^{1/2}+s^{3/2}+s^2)}
\]
on each annulus, with fixed smooth nonnegative nonzero $f$ compactly supported in $(1,2)$, $\delta\in(0,1)$. The axial susceptibility and all other contrasts vanish. Use principal powers. For $\operatorname{Re}s>0$,
\[
 1/(s h_\delta)=s^{-1}+\delta(s^{-1/2}+s^{1/2}+s)
\]
has strictly positive real part. Thus $s h_\delta$ is positive real, giving passive causal polarization current response with the required reality symmetry. At large frequency the susceptibility decays as frequency to the power $-2$. No lossless idealization or gain is used.

Write $Z_1=\langle F,XF\rangle$. With $u=\omega R_j$ and $t=r/R_j$ the radius drops out **exactly**,
\[
 Z_1=\delta N\frac{e^2}{2\pi\beta^2}
 \int_1^2\frac{f(t)}{t}\,dt\int_0^\infty
 [yK_1(y)]^2 h_\delta(-iu)\,du,\qquad y=ut/(\gamma\beta).
\]
Here the inner integral depends on $t$. Consequently $Z_1=C_\beta\delta N+O_\beta(\delta^2 N)$ with $C_\beta>0$ given by setting $h=1$ in the coefficient. To justify the expansion, write $w(u)=(\sqrt u+u^{3/2})/\sqrt2$. The absolute imaginary part of $1/h_\delta(-iu)$ is $\delta w(u)$. For $\delta(\sqrt u+u^{3/2}+u^2)\le1/2$ use $|h|\le2$. Else $|h|\le1/(\delta w)\le C(1+\sqrt u)$ by the reversed inequality. Thus $|h-1|\le C\delta(\sqrt u+u^{3/2}+u^2)(1+\sqrt u)$, integrable against the exponentially decreasing field weight.

## Uniform error estimate despite the growing footprint

Let $Y=\operatorname{Im}Z$. Passivity of the free outgoing kernel gives
\[
 Y\ge\langle p,Wp\rangle,\qquad
 W=-\operatorname{Im}X^{-1}=\frac{l\,w(u)}{R_j f(r/R_j)}.
\]
Indeed the difference is $\operatorname{Im}\langle p,\mathcal Gp\rangle\ge0$, the outgoing radiation term. Inverses refer only to material support. At each positive frequency the volume equation is well posed: set $p=\sqrt a\,v$ with $a=\delta R_j f/l$. Then $h^{-1}-\sqrt a\,\mathcal G\sqrt a$ has negative imaginary part bounded away from zero on the finite support, since there are finitely many annuli. The Maxwell operator is bounded on this bounded-volume $L^2$ space by separating the static Hessian (a bounded Fourier multiplier) from the locally integrable remainder. Coercivity after rotation gives the inverse.

Use the exact equation once in the observation functional,
\[
 |Z-Z_1|=|\langle\mathcal G^\dagger X^\dagger F,p\rangle|
 \le \left(\int \frac{|\mathcal G^\dagger X^\dagger F|^2}{W}\right)^{1/2}\sqrt Y .
\]
The integral includes frequency. We show it is $O(\delta^2 N)$, with all constants independent of radii, $N$ and $\delta$.

On a source annulus of scale $S$, the trial polarization $X^\dagger F$ and its transverse derivatives of orders $m=0,1,2$ have bounds
$C_\beta(\delta/l)S^{-m}e^{-c_\beta\omega S}$.
This follows from the polynomial bound above and the small-argument boundedness of the first two logarithmic derivatives of $yK_1(y)$ (i.e. applying $y\partial_y$), with exponential decay at infinity. No axial derivatives are required. For a target of scale $R$:

* If $S=R$, transfer both transverse derivatives to the smooth source. The scalar kernel in absolute value integrates to at most $C l R$ over this annulus, since $1/|x|$ is locally integrable even on a plane. The field is bounded by $C\delta(1+(\omega R)^2)e^{-c\omega R}/R$.
* If $S<R$, separation is at least $R/2$. Differentiate the scalar kernel directly and integrate over the source volume $O(l S^2)$. The resulting bound is $C(\delta/R)(S/R)^2(1+\omega R)^2 e^{-c\omega S}$.
* For $S>R$ the same argument gives $C(\delta/S)(1+\omega S)^2e^{-c\omega S}$.

The larger-source sum is geometric. For smaller sources the only delicate sum is $\sum_{S<R}(\omega S)^2e^{-c\omega S}$, uniformly bounded by splitting at $\omega S=1$ and using geometric spacing on either side. Thus the total adjoint field is bounded by $C\delta/R$ for **every frequency** on the target annulus. Integrating its square against $W^{-1}$ costs at most
\[
 C(\delta/R)^2(l R^2)(R/l)\,\frac1R
 \int_0^\infty\frac{du}{w(u)}=O(\delta^2)
\]
per target. The frequency integral is $\sqrt2\pi$. Fractional powers in the material were chosen to ensure integrability at both ends.

It follows that $0\le Y\le C\delta^2N+C\delta\sqrt{NY}$, hence $Y=O(\delta^2N)$ and $Z=C_\beta\delta N+O(\delta^2N)$. One may first make these estimates on compact frequency intervals with the same constants and then pass to the limit. In particular, this is not an assumption of additive independent scatterers or a Born approximation to the loss.

Take $N=\lceil\delta^{-3/2}\rceil$ and let $\delta\downarrow0$. The loss tends to zero as $O(\sqrt\delta)$ while the phase grows as a positive constant times $\delta^{-1/2}$. Every finite member can use a sufficiently distant reference to make its correction arbitrarily small. The price is enormous transverse radius, long interaction time, increasingly large low-frequency permittivity and increasingly low material frequency scales. Bounding any of those would change the optimization.

## The exact-zero endpoint

For finite scatterers, $p_0=0$ gives only zero phase. Vanishing total loss forces zero outgoing radiated power almost everywhere in frequency, hence zero exterior scattered field by outgoing uniqueness and continuation into the connected vacuum containing the trajectory. Vacuum attains zero.

For clarity the extension to transversely infinite slabs uses the usual causal limiting-absorption interpretation of the Green tensor. Assume the retarded fields exist with their nontangential boundary values when tested on smooth finite transverse-wavevector bands in a vacuum half-space. Test the scattered field above the slab against any such packet with transverse support $|k_\perp|<K$ and compact axial test support above the slab. The resulting scalar is analytic for $\operatorname{Re}\omega,\operatorname{Im}\omega>0$. Indeed the incident field in a neighborhood of the material is analytic there by the Bessel formula, exponentially decaying in transverse radius, and $z$ is bounded there. Cut this incident solution off smoothly inside the vacuum bore and outside a slightly larger axial interval. Its equivalent free Maxwell sources are analytic square-integrable sources off the material. The difference of the passive and free retarded responses to these sources is the desired scattered solution since the incident field on the material is unchanged. This avoids continuing the current of an infinite trajectory directly.

For real $\omega>K$, every tested wave propagates, and zero total loss forces its outgoing amplitude to vanish almost everywhere. The Luzin–Privalov boundary uniqueness theorem on a half-disk above a subinterval then makes the tested analytic function identically zero. Vary the packet and $K$ to obtain zero throughout the upper vacuum half-space at complex frequency, then continue the source-free scattered field through the vacuum bore. The boundary limit on the trajectory vanishes as well. Thus evanescent waves alone do not evade the all-frequency zero-loss requirement in this setting. The positive-budget result needs no assumptions about infinite scatterers.
