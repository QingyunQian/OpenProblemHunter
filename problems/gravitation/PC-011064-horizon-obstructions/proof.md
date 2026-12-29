# Two obstructions to simultaneous Hamiltonian HHPS actions

We give the negative, class-specific answer allowed in PC-11064. The first obstruction uses an integrated boundary condition and works even with singular angular modes. The second is independent of that condition and allows a variable horizon angular momentum. Both concern an ordinary reduced Hamiltonian action. A flux-modified charge bracket need not have this meaning.

Write $\alpha=2\pi T_R,\ \beta=2\pi T_L$. Use [HHPS](https://arxiv.org/pdf/1810.01847), equations (3.3)–(3.5), (4.1)–(4.9) and (5.1)–(5.6). We use two exact identities on the exterior Kerr collar. For the axial vector $\Phi=\partial_\varphi$,
$$
 \zeta_0=\Phi+\frac{2M^2}{a}\partial_t,\qquad
 \bar\zeta_0=-\frac{2M^2}{a}\partial_t,\qquad
 \zeta_0+\bar\zeta_0=\Phi . \tag{1}
$$
For $s=r-r_+>0$,
$$
 \zeta_m(s)=-im s(w^+)^{im/\alpha},\qquad
 \bar\zeta_m(s)=-im s(w^-)^{im/\beta}. \tag{2}
$$
Indeed $s=(r_+-r_-)w^+w^-/y^2$. For the right generator the two log derivatives contributing are $\alpha(w^+)^{im/\alpha}$ and $-(\alpha+im)(w^+)^{im/\alpha}$. The left calculation exchanges the signs labeling the coordinates. The formulas work also for negative $a$.

## 1. A single integrated condition on the two branches

Consider phase spaces through Kerr with the following boundary prescription.

* Identify a fixed axial vector on the regulated corner, using the reference Kerr axial coordinate. Take field-independent HHPS generators in the chosen identification with the background, or use the charge one-form linear in a held-fixed vector at each field, with the two zero modes summing to that same axial vector.
* The two **smooth zero modes** have a common corner prescription. For example regulate by the same constant Boyer–Lindquist time and radius spheres tending to the bifurcation sphere, with the same orientation for adding charges. The nonzero modes may use the separate future and past regulators in the question. More generally allow separate zero-mode prescriptions if their integrated variations agree with the common prescription in the limit. This is a matching condition on just two integrals. No equality of local flux densities is needed.
* On these cuts, use the Einstein Iyer–Wald charge variation plus a common Wald–Zoupas term $\iota_\xi B(g,\delta g)$ with $B$ a spacetime three-form linear in the variation. This includes $B=*X/(16\pi)$ of HHPS. Other improvements are allowed if their combined zero-mode variation vanishes. Exclude additional edge contributions to the axial charge. The cuts and $\Phi$ are held fixed in computing variations, and $\Phi$ is tangent to the cuts.
* Impose the integrated condition that the regulated horizon Komar angular momentum has zero variation on the phase space:
$$
 \lim_{\epsilon\downarrow0}
 \delta\!\left[-\frac1{16\pi}\int_{S_\epsilon} *d\Phi^\flat\right]=0 . \tag{3}
$$
  This holds, for instance, when the limit is fixed and convergence is differentiable. This is a **horizon** restriction, stronger than just fixing angular momentum at infinity. A simultaneous reversal of orientation or Komar sign has no effect. If opposite orientations are used for the two branches, use the corresponding difference instead of sum below.

**Theorem.** In this class no nontrivial pair of commuting Hamiltonian Witt towers exists with the specified zero modes, for any central charges. In particular one cannot obtain the claimed $12J$.

To prove this write the Einstein charge one-form on a regulated cut as the integral of $\delta Q_\xi-Q_{\delta\xi}-\iota_\xi\Theta+\iota_\xi B$, where $Q_\xi=-*d\xi^\flat/(16\pi)$ and the second term is zero for a fixed generator. On adding the two zero modes, linearity and (1) give the integrand for $\Phi$. Each contracted three-form pulls back to zero, since evaluating it inserts three vectors tangent to a two-dimensional cut. This is exact even for a nonaxisymmetric metric. The integral that remains is precisely the variation in (3). One may excise angular caps before taking the limit if the additional boundary terms have zero net axial variation.

If the charges are integrable, $H_0+\bar H_0$ is therefore locally constant on the reduced space. Its Hamiltonian vector field vanishes. Write $Y_m,\bar Y_m$ for the generated vector fields there. Central terms act trivially on vector fields, while the cross brackets vanish. Hence for $m\ne0$
$$
 0=[Y_0+\bar Y_0,Y_m]=imY_m,\qquad
 0=[Y_0+\bar Y_0,\bar Y_m]=im\bar Y_m
$$
up to the common infinitesimal-action sign. The opposite-mode brackets then kill each zero mode too. Constant Hamiltonians cannot realize a nonzero Virasoro class: in $[m,-m]$ a constant shift changes only the term linear in $m$, whereas the cubic coefficient is invariant. The action is trivial.

This proof also gives a necessary test for any proposed evasion: with common axial normalization, a nontrivial tower needs a varying horizon moment or a surviving axial variation from branch mismatch, edge variables or another improvement. Vanishing merely at the single Kerr solution is insufficient for the argument. It is the constraint on the whole phase space that gives the obstruction.

## 2. Angular regularity at the rotation axis

There is an independent issue even when (3) is dropped. First consider the class with the exact HHPS representatives on an open exterior collar, up to gauge perturbations locally square-integrable across the rotation axis away from the horizon. Require the metric tangent vectors to be locally square-integrable on that open collar in a smooth positive tensor norm. This permits arbitrary divergence as one goes to the bifurcation sphere.

At a fixed $r>r_+$ and time $t$ the phases in (2) equal $e^{im\varphi}$ times a unit complex constant. The vector fields have no polar component, and their Boyer–Lindquist coefficients have no $\theta$ dependence. For either generator $\xi_m$, the mixed variation is
$$
 (\mathcal L_{\xi_m}g)_{r\varphi}
 =g_{rr}\partial_\varphi \xi_m^r
   +g_{\varphi t}\partial_r \xi_m^t+
      g_{\varphi\varphi}\partial_r \xi_m^\varphi .
$$
At either pole the last two terms are $O(\sin^2\theta)$ for fixed $r,t$. The first has limiting modulus
$$
              m^2\,\frac{r^2+a^2}{r-r_-}>0 .
$$
Here $g_{rr}=(r^2+a^2\cos^2\theta)/[(r-r_+)(r-r_-)]$. In a smooth auxiliary spatial metric the norm of $\partial_\varphi$ is $O(\sin\theta)$ and that of $\partial_r$ is bounded on compact subcollars. Thus the square norm integral dominates a positive multiple of $\int_0^{\theta_0}d\theta/\sin\theta$, which diverges. One can use the auxiliary metric $dr^2+d\theta^2+\sin^2\theta\,d\varphi^2+dt^2$ on such a subcollar. The estimates are uniform on a compact radial and time rectangle. For real and imaginary parts integrate the squared angular harmonics. A locally square-integrable addition cannot repair the defect.

Consequently even a single nonzero mode fails to be an admissible tangent in this class. Boundary counterterms of any kind that leave the interior transformation unchanged cannot cure it. This is a polar obstruction on ordinary exterior points, separate from the familiar oscillation as $w^\pm\to0$.

## 3. A class allowing shrinking polar caps

For completeness there is a version where the exact mode need only be recovered weakly away from the axis. Use a local radial scalar $\mathcal R$ near the north pole, obtained as the real part of the appropriate branch of $(48M^2/W)^{1/6}$ where $W$ is the complex quadratic Weyl invariant with
$$
              W=\frac{48M^2}{(r+ia\cos\theta)^6}
$$
on Kerr. See [Abdelqader and Lake, (A.2)](https://arxiv.org/pdf/1412.8757). Hold the reference $M$ fixed. There is a smooth root on a sufficiently small cap and radial collar giving $\mathcal R=r$ on the background. Complexify the real linearized scalar when using complex modes. Naturality gives $\delta_\xi\mathcal R=\xi^r$ under an infinitesimal diffeomorphism. The comparison uses fixed regulated cuts and a fixed identification with Kerr. We are not treating a coordinate-dependent perturbation at a fixed point as a gauge-invariant observable.

Allow the representatives to depend on the regulator. On stretched cuts $r=r_++s$, with $t=t(s)$ constant over the sphere on each cut, write the HHPS phase as $e^{im\varphi}c_m(s)$ with $|c_m(s)|=1$. Consider boundary conditions imposing finite integrated angular energy of the first radial coefficient at Kerr, in the weak form
$$
 \liminf_{s\downarrow0}
 \int_{0<\theta<\theta_0}
 \left|\nabla_{S^2}\left(\delta\mathcal R/s\right)\right|^2
 \,d\Omega <\infty . \tag{4}
$$
Use the round angular metric or any uniformly equivalent smooth one. The condition need only be imposed on the symmetry perturbations. For a more general phase space it can refer to the residual coefficient after subtracting specified regular data with bounded first-coefficient angular gradient. The important point is that (4) does not impose a phase limit at the bifurcation sphere.

Require a regulated representative of the HHPS mode to retain its leading normal action: after division by $c_m(s)$ the coefficient $\delta\mathcal R/s$ tends distributionally on each compact subannulus of the punctured cap to $-im e^{im\varphi}$. This allows arbitrary changes within shrinking polar caps and subleading interior changes. Adding regular gauge terms with uniformly bounded angular energy cannot change the conclusion, by subtracting them before the test.

The limiting profile has angular energy on $\epsilon<\theta<\theta_0'$ equal to
$$
            2\pi m^4\int_\epsilon^{\theta_0'}\frac{d\theta}{\sin\theta}
$$
for any $\theta_0'<\theta_0$. The liminf of the regulated energies is at least this number. Indeed along a subsequence of bounded energy the gradients have a weakly converging subsequence in $L^2$ on the subannulus, and distributional convergence identifies its limit. The scalar phase division leaves angular norms unchanged. Sending $\epsilon$ to zero contradicts (4). For real generators use the two real components, since a finite bound for a full tower gives finite energies for both components with a common uniform bound when imposed as a norm bound. Alternatively fix a single real harmonic and pass to a subsequence of convergent phases along its liminf; the limiting angular integral has half the same divergent coefficient for representatives agreeing with the harmonic off shrinking caps.

Sections 1–3 give separate classes. Section 1 does not use polar regularity. Sections 2–3 do not use fixed horizon angular momentum. They leave open prescriptions changing the axial moment and allowing genuinely singular polar behavior or changing the leading action. The obstruction complements the local integrability issue discussed by [Chandrasekaran and Speranza](https://arxiv.org/abs/2009.10739) and the integrated temperature condition of [Chen](https://arxiv.org/abs/2009.11273).
