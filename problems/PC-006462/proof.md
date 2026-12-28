# A short-time power comparison for two fixed cutoffs in projected test-field dynamics

Section 1a uses two fixed cutoff functions. Section 2 instead adapts the weights to the state at each time to enforce matched coefficients. That extra freedom can also operate with finite moments. The product projection and symmetrization are assumptions.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9721#issuecomment-8112494061) points to the existing test-operator ambiguity after [KKL Eq. (19)](https://arxiv.org/abs/1912.02556).

## Claim

In the product test-field truncation of Kamiński, Kolanowski and Lewandowski (KKL), one can retain all the background correlations in a finite weighted weak evolution. The reduced dynamics are not singled out by reality, unitarity and the scalar clock. For backgrounds exhibiting the divergent moment there are **two positive volume weights with the same clock normalization and the same kinetic coefficient throughout an interval**, identical near both endpoints, that give different final field powers from a common initial Gaussian. The effect already occurs for the free massless problem. There is even a version using unsymmetrized test bras on a regular interval.

This is a statement about the ambiguity of projecting a truncated equation. An exact constraint multiplied by an invertible lapse, with states and observables transformed consistently, need not have any such ambiguity. The result does not infer a failure of time-reparametrization invariance of the fundamental theory.

## 1. Retaining mixed moments

Set fiducial constants and $\hbar$ to one. Use the interaction picture of KKL (17)–(19), with normalized background $\psi$, positive frequency $H$, and $a_T$ evolved by $H$. Suppose
$$
 \phi=H^{-1/2}\psi\ne0,\qquad \phi\in D(H).
$$
These infrared and energy assumptions allow broad states, e.g. spectral packets supported in a finite interval bounded away from zero. The comparison below concerns times with $\|a_T^2\phi\|^2=\infty$, the volume tail problem, not additional divergences at zero clock energy. For bounded decaying real weights $f_T(x)$ with bounded $x^4 f_T(x)$ write
$$
 c=\operatorname{Re}\langle\phi,f_T(a_T)H\phi\rangle,\quad
 m=\langle\phi,f_T(a_T)\phi\rangle,\quad
 v=\langle\phi,(x^4 f_T)(a_T)\phi\rangle .
$$
Use nonnegative $x$ for scale factor. On the positive volume sector this is equivalently a function of volume. No product of separate background expectations appears.

Here is a precise reduced-action choice. Before taking expectations the free-mode pencil has kinetic coefficient $H^{-1}$ and spring coefficient $H^{-1/2}a_T^4 H^{-1/2}$. Change the background variable by writing the product state as $H^{1/2}\phi\otimes\chi(T)$ and taking the congruence by $H^{1/2}$ on the pencil. The clock, kinetic and spring entries become $H,I,a_T^4$. In the interaction picture $\phi$ is fixed. Test these entries on the left by $f_T(a_T)$ and use the Hermitian part of the clock entry. Define the action on the product ansatz by
$$
 \int\left[c\,\frac i2(\langle\chi,\dot\chi\rangle-\langle\dot\chi,\chi\rangle)
 -\frac12\langle\chi,(m p^2+k^2 v Q^2)\chi\rangle\right]dT.
$$
The weighting is done before closing the forms. One can first cap $x^4$ and then remove the cap in the weighted matrix elements by dominated convergence. This never evaluates an undefined unweighted moment. Symmetrizing is a prescription, explicitly part of this construction. For smooth $c>0$, variation and normalization $\xi=\sqrt c\,\chi$ give
$$
 i\dot\xi=\tfrac12(Ap^2+k^2 BQ^2)\xi,\qquad A=m/c,\quad B=v/c. \tag{1}
$$
The term $i\dot c\,\chi/2$ before normalization is essential. For merely continuous coefficients the normalized action after this substitution gives the same definition. Each real quadratic Hamiltonian acts by a unitary metaplectic propagator, obtained by lifting the fundamental symplectic path from the identity. Equivalently solve $\dot Q=A p,\ \dot p=-k^2 B Q$ and propagate the covariance. The finite-mode statement suffices for mode powers.

For the baseline $f_R(x)=\exp[-(x/R)^4]$, $c\to\langle\phi,H\phi\rangle=1$ uniformly over any compact clock interval. Indeed the image of $\phi$ under the strongly continuous background evolution on a compact time interval is compact, and $f_R(a)\to I$ strongly with norm bounded by one. Move the weight onto the first vector and bound the other by $\|H\phi\|$. Large finite $R$ therefore guarantees $c>1/2$. Positivity of $m$ is immediate and $v>0$ when the state has positive-volume support. All entries are continuous. The cutoff can be held fixed in time. Already for such weights $B/A$ depends strictly on $R$ for a nontrivial scale-factor distribution: differentiation with respect to $R^{-4}$ gives minus the variance of $x^4$ under the normalized tilted measure. A common rescaling of both coefficients cannot account for this.

## 1a. Final powers with fixed cutoff functions

Fix two scales $R_1<R_2$ in advance and use $f_{R_i}$ at all clock times, independently of the state. Consider the class obeying Section 1 with $c_i>0$ on a right neighborhood of preparation and non-point scale distribution there at preparation. This includes divergent fourth moments at that instant provided the stated domain assumptions hold and the two cutoffs have positive clock factors. For any such background the variance argument gives $B_1/A_1\ne B_2/A_2$ initially. No independent tuning at successive times is used.

For a fixed nonzero mode k take the same centred Gaussian with zero symmetrized position-momentum covariance and initial variances $U,P>0$. In elapsed clock time t the transfer coefficients from (1) obey
$$
 u_i(t)=1-\tfrac12 k^2 A_i(0)B_i(0)t^2+o(t^2),\qquad
 w_i(t)=A_i(0)t+o(t).
$$
Indeed insert the momentum equation into the position integral once and use continuity of the coefficients on the shrinking integration triangle. Thus the measured position variance at the observation clock is
$$
 U+t^2[P A_i(0)^2-k^2 U A_i(0)B_i(0)]+o(t^2).
$$
The difference of the quadratic coefficients, divided by U, is affine in $P/U$ and cannot vanish identically. Equality of its slopes would give identical positive A, then equality of its intercepts would force identical B. Consequently every positive variance ratio except at most one yields different final powers for all sufficiently short positive intervals. For example test the two fixed Gaussian preparations with variance ratios one and two in the same canonical units. At least one distinguishes the pair. A common conversion factor preserves this difference.

This comparison does not hold both endpoint coefficients fixed, and can also apply at finite moments. It answers the fixed-cutoff question only within the selected projected dynamics. The following stronger matching of coefficients uses state- and time-dependent controls and has a different interpretation.

## 2. State-dependent weights with matched clocks

Fix a compact interval $[T_i,T_f]$ with positive-volume support and with divergent fourth moment on a dense set of interior times. For the quantizations with KKL property (5) this follows by applying it to the normalized $\phi$, for which $H\phi\ne0$. A finite fourth moment implies a finite first moment, so a finite fourth moment is possible at most at one time. No such inference is needed for a sector without property (5). This last hypothesis is used only to locate a regular point of the following moment construction. More generally one divergent time in a locally constant-rank patch suffices. At time $T$ consider real linear functionals on smooth real compactly supported tests $h$ in $0<x<\infty$:
$$
 M(h)=\langle\phi,h(a_T)\phi\rangle,\quad
 C(h)=\langle\phi,h(a_T)H\phi\rangle,\quad
 V(h)=M(x^4 h).
$$
$M,\operatorname{Re}C,\operatorname{Im}C$ are finite measures (the latter two signed), by spectral projection and Cauchy–Schwarz. At a divergent time $V$ is a locally finite positive measure of **infinite** total mass. It cannot be a linear combination of those three, by testing on an exhaustion by compact sets. This gives independent control of the spring even if the other three functionals are dependent.

Choose a patch where the first three have maximal rank $r$, using $r$ test functions with a nonzero minor. This is open by continuity. At a divergent point there choose one further test making the minor augmented by $V$ invertible. On a smaller patch solve that finite real linear system for a linear combination $h_T$ of the fixed tests with
$$
 M(h_T)=C(h_T)=0,\qquad V(h_T)=1.
$$
The omitted rows still vanish by constant rank. The coefficients are continuous and bounded on a compact subpatch, smooth for smooth background vectors. In particular for bounded energy support both time-dependent vectors in the spectral pairings have derivatives of every order. Take a nonzero smooth nonnegative time bump $b$ inside that subpatch. Then
$$
 f_T^{(1)}=f_R,\qquad f_T^{(2)}=f_R+\delta b(T)h_T
$$
have identical $m$ and complex clock entry. For sufficiently small $\delta>0$ both are strictly positive, and can even be kept decreasing with $x$, since the common compact support of the corrections stays away from zero and infinity. Thus the spring difference is exactly $\delta b/c$. Once constructed the two weight functions are fixed for the comparison, independent of the mode or its measurement. Time-dependent volume weights are allowed here. Outside the patch both reductions use the very same law.

**Unsymmetrized variant.** On any sufficiently small constant-rank patch where $\operatorname{Im}C$ is nonzero as a functional, choose a fixed compact test $g$ with $\operatorname{Im}C(g)$ bounded away from zero. Replace the baseline on that interval by
$$
 f_R-g\,\operatorname{Im}C(f_R)/\operatorname{Im}C(g).
$$
The correction tends uniformly to zero, so the baseline remains strictly positive with positive clock. If the imaginary row vanishes identically on a patch no correction is needed (take the zero-volume sector absent). Such a patch can be chosen within the maximal-rank region by shrinking it. Repeat the construction there. Now the projected clock is real **before** taking a Hermitian part. The weak testing of KKL (18) corresponds formally to the left operator $H^{-1/2} f_T(a_T) H^{1/2}$ in (19). More precisely the three entries are defined by the congruent pencil and bounded weighted products above, avoiding a claim that the composite is everywhere defined. Dividing the weak equation by the positive real clock directly gives (1). This variant needs no replacement of complex expectations by products of averages.

## 3. A final power difference

Let $s(T)=\int_{T_i}^T A(t)dt$ and $s_f=s(T_f)$. With common initial operators the exact Volterra equation is
$$
 Q(T)=Q_i+s(T)p_i-k^2\int_{T_i}^T [s(T)-s(t)] B(t)Q(t)\,dt .
$$
By iteration on a finite interval the transfer coefficients $(u,w)$ in $Q_f=u Q_i+w p_i$ are entire in $k^2$. For the two prescriptions,
$$
 u_2-u_1=-k^2 I+O(k^4),\quad w_2-w_1=O(k^2),\qquad
 I=\int [s_f-s(t)]\,\delta b(t)/c(t)\,dt>0 .
$$
Take the common instantaneous vacuum at the initial endpoint, with variance ratio $\langle p_i^2\rangle/\langle Q_i^2\rangle=k^2 B_i/A_i$ and zero symmetric cross covariance. Then
$$
 \frac{\langle Q_f^2\rangle_2-\langle Q_f^2\rangle_1}{\langle Q_i^2\rangle}
 =-2k^2 I+O(k^4).
$$
Hence the difference holds on an open band of positive wavenumbers, and by analyticity except possibly isolated positive wavenumbers for this initial prescription. This finite-band comparison does not require extending the instantaneous vacuum to the ultraviolet. The same low-frequency choices may be joined to a common ultraviolet prescription. Multiplying by $k^3/(2\pi^2)$ or a common nonzero endpoint conversion factor preserves the discrepancy. The free scalar perturbation has zero additional potential for an identically vanishing inflaton potential, and each tensor polarization has the same oscillator form up to fixed canonical normalizations. Thus both mode power spectra are affected. The weights coincide on neighbourhoods of preparation and observation, eliminating a change of endpoint convention.

This supplies a finite law and a nonuniqueness result within the dressed test-field approximation. Background and perturbation are still separated as in KKL (17). The background correlations inside (19) have **not** been factorized. The argument neither chooses a fundamental lapse nor calculates a CMB spectrum for an inflationary model with backreaction. The references and the distinction between the divergence result and this fixed-clock test are in the README.
