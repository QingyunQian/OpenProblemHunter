# Partial result: Conditional threshold-matching criterion for an independent strong CP datum

## Scope and conditional nature (partial result)

This submission is a **conditional partial result**, not a full solution to PC-5313. Specifically:

- **What is proved here (conditional implication):** *Conditional on* assuming a UV completion family in which a heavy vectorlike Dirac quark's mass phase $\alpha$ is allowed to vary freely at fixed UV gluonic angle $\theta_{\rm UV}$, fixed heavy mass modulus, fixed light quark masses, and fixed short-distance gauge coupling (together with a common index-preserving measure and finite-volume sum over topological sectors), matching the normalized topological-source functional forces the low-energy EFT to retain an independent strong CP datum $\varphi = \bar\theta_{\rm light}$. We also establish the exact sector-support quotient criterion ($d(\varphi-\varphi') \equiv 0 \pmod{2\pi}$) and show that weak CKM data (the Jarlskog invariant $J_{\rm CKM}$ and left-handed squares $Y_i Y_i^\dagger$) do not fix the boundary value $\theta_{\rm UV}+\arg\det(Y_u Y_d)+\alpha$.
- **What is NOT proved (remains open):** Allowing the heavy mass phase $\alpha$ to vary freely at fixed $\theta_{\rm UV}$ amounts to **assuming** an independent CP-odd input in the UV family rather than deriving from a fundamental physical principle that every physically admissible UV completion of QCD must contain such a free phase. In particular, this argument does **not** exclude UV completions in which an independent physical principle, symmetry, or dynamical mechanism—such as Peccei–Quinn relaxation, Nelson–Barr / spontaneous CP breaking, parity or left–right symmetry, or any UV mechanism locking $\arg\det M_H \equiv -\theta_{\rm UV}-\arg\det M_{\rm light} \pmod{2\pi}$—fixes the total phase to zero. Determining whether any physical principle forces nature's UV completion to include an unconstrained CP-odd phase remains open.

## Statement of the condition

There is a **conditional** yes—relative to an explicitly assumed UV completion family—even when the bare UV gluonic angle $\theta_{\rm UV}$ is held fixed at zero. Impose the following global and UV matching assumptions:

* **Global and regulator structure:** Use closed finite Euclidean four-tori, ordinary $SU(3)$ bundles with integer charge $Q=\int q$, a common regulator and measure, and the sum over all sectors before any thermodynamic limit. Normalize the source by the insertion $\exp(i\int Jq)$ including its contact prescription. Require matching of this functional divided by its value at $J=0$. No mass-dependent retuning of the phase of the fermion measure is allowed.
* **Assumed UV completion family (key hypothesis):** Take all quarks massive, and **assume** that the low-energy theory must match across a UV family containing a heavy vectorlike fundamental Dirac threshold with a **freely variable complex mass phase** $\alpha$ at fixed heavy mass modulus $m$, fixed light masses $M$, fixed short-distance gauge coupling, and fixed UV gluonic phase $\theta_{\rm UV}$ (in particular $\theta_{\rm UV}=0$ is allowed). The heavy quark has no coupling besides color and its mass, and by assumption there is no dynamical axion, single-sector projection, or UV symmetry/constraint tying the heavy mass phase $\alpha$ to $\theta_{\rm UV}$ or other couplings.
* **Zero-source matching:** Match also at zero auxiliary source, meaning that the derivatives at $J=0$ must be those of the matched vacuum. In finite volume we may test a constant $J=j$ over a full period; equivalently one can use all derivatives at zero for an analytic regulated functional.

**Explicit caveat on the UV hypothesis:** Letting $\alpha$ vary freely at fixed $\theta_{\rm UV}$ already supplies an independent CP-odd parameter in the assumed UV family (multiplying a local dimension-three mass operator rather than the dimension-four gluonic operator). We do **not** claim a physical principle forcing a UV completion of QCD to contain this free phase. Any UV completion in which a symmetry or dynamical mechanism fixes the total invariant phase to zero—for example Peccei–Quinn, Nelson–Barr, parity/left–right symmetry, or a UV locking condition $\arg\det M_H = -\theta_{\rm UV}-\arg\det M_{\rm light} \pmod{2\pi}$—lies outside the unconstrained family and is **not** excluded by the test below. What the theorem answers is the conditional question: *given* a UV family in which the heavy quark mass phase is an independent input, can the low-energy EFT discard that phase once the heavy quark is integrated out?

## Exact threshold test

Conditional on the assumed UV family above, write the heavy mass as $m e^{i\alpha\gamma_5}$ with $m>0$, choosing the index sign $n_+-n_-=Q$ in the convention of the question. The ratio of determinants for two phases follows by pairing the nonzero modes of the anti-Hermitian massless Dirac operator. Each pair contributes
$$
 \det\begin{pmatrix} m e^{i\alpha}&i\lambda\\ i\lambda&m e^{-i\alpha}\end{pmatrix}=m^2+\lambda^2 .
$$
The zero modes supply $m^{n_++n_-}e^{i\alpha Q}$. With a fixed positive-real-mass reference measure and an index-preserving prescription this gives
$$
 \frac{\det(D+m e^{i\alpha\gamma_5})}{\det(D+m)}= e^{i\alpha Q}.
$$
The real determinant, including all ordinary coupling thresholds and irrelevant operators it induces, is identical across the assumed family. The phase is exact even at finite $m$ and survives taking $m$ large at fixed matched low-energy gauge coupling. Rotating the light masses to positive values contributes $\arg\det M$ in the same convention. With $\theta_{\rm UV}$ fixed this gives
$$
 \varphi=\bar\theta_{\rm light}=\theta_{\rm UV}+\arg\det M+\alpha\pmod{2\pi}
$$
in pure vectorlike matching. A counterterm $-\alpha Q$ in the phase would change the stipulated UV family.

To see **conditional necessity over this UV family**, let $a_n$ be the fixed-sector integrals with all masses positive and zero angle, including the common heavy modulus. For a constant probe one has
$$
 G_\varphi(j)=\frac{\sum_n a_n e^{in(\varphi+j)}}{\sum_n a_n e^{in\varphi}},\qquad
 \frac{\widehat G_\varphi(1)}{\widehat G_\varphi(0)}
 =\frac{a_1}{a_0} e^{i\varphi} .
$$
Use Fourier coefficients with kernel $e^{-inj}$. Take nonvanishing normalizations, in particular near zero. In this vectorlike setting $a_0,a_1>0$ with a regulator supporting both sectors. Positive masses remove zero-mode suppression to zero, and the positive determinant and gauge measure give a positive integral over each nonempty sector of positive measure. One can represent a unit bundle by a winding-one clutching function on the boundary of an embedded ball and use a smooth connection on it. No dilute gas approximation or classical minimum on the torus is needed.

Consequently, two UV theories in the assumed family with identical phase-blind data ($m$, $M$, $g_s$, $\theta_{\rm UV}$) but distinct heavy phases $\alpha$ give different **normalized** functionals. Even a derivative at zero separates small phases since
$$
 \left.\partial_\varphi\partial_j\log G_\varphi(j)\right|_{\varphi=j=0}
 =-\operatorname{Var}_0(Q)<0 .
$$
The one-point density is the integrated response divided by the volume by translation invariance. For an infinite-volume local version assume differentiability through second order with convergence of these derivatives and strictly positive limiting susceptibility. Then the density response persists. The finite-volume matching conclusion needs neither this dynamical input nor a proof of a mass gap. In particular, the argument does not exchange a fixed-sector infinite-volume limit with the sector sum.

A fixed-zero light theory ($\varphi \equiv 0$) with the same measure and light parameters produces a single functional $G_0(j)$ and therefore fails to match the entire assumed UV family. Coding the heavy phase into a constant offset of $J$, a light mass phase, or a vacuum boundary character carries precisely the missing datum, even if it is never called a coupling. Conversely—as verified explicitly in `verify.py`—on any UV locus where an independent UV principle locks $\alpha \equiv -(\theta_{\rm UV}+\arg\det M) \pmod{2\pi}$ so that $\varphi \equiv 0$, every member of that constrained UV theory produces the single functional $G_0(j)$ and is fully consistent with a fixed-zero light description. Likewise, at a single completely specified UV point the datum $\varphi$ is **predicted** by matching. Thus the necessity of an independent low-energy parameter $\bar\theta_{\rm light}$ established here is strictly **relative to the assumed UV family** with freely varying $\alpha$, and does not rule out UV completions that fix the total phase to zero.

## General criterion and clustering

More generally, on a fiber of UV completions over fixed other data let only the sector phase vary. Put $S=\{n:a_n\ne0\}$ and let $d$ generate the subgroup of $\mathbb Z$ spanned by all differences in $S$. Ratios of Fourier coefficients show that two angles give identical normalized probes exactly when $d(\varphi-\varphi')=0\bmod 2\pi$. Indeed the phase ratio must be constant on $S$, which also suffices. For one sector $d=0$. For full support $d=1$. Thus the phase is needed precisely when the allowed UV fiber has nonconstant image in the resulting quotient circle, with the quotient a point for $d=0$. In the vectorlike case absent sectors are genuinely absent from the measure. In more general theories apply the comparison also to insertions if sector integrals can vanish by cancellation.

Cluster decomposition by itself does not select a nontrivial angle. Even strengthening it to multiplicativity of an extra normalized sector weight for gluing independent charge contributions gives $w(n+m)=w(n)w(m)$, $w(0)=1$. Reflection conjugacy gives $w(-n)=w(n)^*$, hence $w(n)=e^{in\theta}$. This admits $w=1$. Ordinary clustering of local observables alone need not imply this gluing postulate. In a family of clustering pure phases, a classical mixture of phases distinguishable by a local expectation fails clustering by the variance of that expectation. This fact does not exclude the pure zero-angle choice. A UV constraint fixing the total phase (such as Peccei–Quinn, Nelson–Barr, or parity/left–right symmetry) maps the allowed UV fiber to a single point in the quotient circle and removes the need for an adjustable light input.

## Weak matching

One can keep the SM weak interactions fixed, including their CP phase, throughout the heavy determinant comparison. Take the new heavy field to be a weak singlet with hypercharge zero and a conserved heavy number, with product gauge group. Use $Y_u,Y_d$ in a common basis and a real Higgs vacuum expectation value. Conventional weak data depend on the left squares $Y_iY_i^\dagger$ and contain the rephasing-invariant quartet
$$
 J_{\rm CKM}={\rm Im}\left(V_{ud}V_{cs}V_{us}^*V_{cd}^*\right).
$$
They cannot determine the strong invariant. For example multiplying one right-handed Yukawa column by $e^{i\delta}$ preserves both left squares, including a nonzero quartet, and changes $\arg\det(Y_uY_d)$ by $\delta$. When used as a mere change of variables the anomalous shift of the gluonic phase compensates. When varied at fixed measure and fixed gluonic phase these are distinct inputs. This supplies a second realization of the same conditional freedom even without the extra heavy field, in the usual SM sector convention with no independent observable Abelian background flux in this rephasing test; as before, it assumes that no UV symmetry constrains $\arg\det(Y_u Y_d)$ relative to $\theta_{\rm UV}$.

In a fixed renormalization convention weak running and threshold matching transport the boundary value $\theta_{\rm UV}+\arg\det(Y_uY_d)+\alpha$ and generate other CP-odd Wilson coefficients. Infinitesimally the angle change includes $\delta\theta+{\rm Im\,tr}(Y_u^{-1}\delta Y_u+Y_d^{-1}\delta Y_d)$, with heavy mass phases transferred on removal. Weak matching fixes changes for specified UV data. It cannot fix the boundary value from the quartet. The heavy determinant ratio holds configuration by configuration even with the weak sector present. The Fourier test then only needs nonzero sectors, with no positivity claim for a chiral determinant. This conclusion is independent of the disputed size or even presence of particular logarithmic weak contributions.
