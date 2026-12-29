# When threshold matching forces an independent strong CP datum

## Statement of the condition

There is a conditional **yes** with even the bare gluonic angle held fixed at zero. Impose the following physical matching requirement.

* Use closed finite Euclidean four-tori, ordinary $SU(3)$ bundles with integer charge $Q=\int q$, a common regulator and measure, and the sum over all sectors before any thermodynamic limit. Normalize the source by the insertion $\exp(i\int Jq)$ including its contact prescription. Require matching of this functional divided by its value at $J=0$. No mass-dependent retuning of the phase of the fermion measure is allowed.
* Take all quarks massive. Require a light theory applicable below a vectorlike fundamental Dirac threshold with **general complex mass**, at fixed heavy mass modulus, fixed light masses and fixed short-distance gauge coupling. The heavy quark has no other coupling besides color and its mass. Fix the UV gluonic phase once in a specified fermion basis. In particular it can vanish. There is no dynamical axion, projection on one charge, or constraint tying the heavy mass phase to other couplings.
* Match also at zero auxiliary source, meaning that the derivatives at zero must be those of the correct vacuum. In finite volume we may test a constant $J=j$ over a full period. Equivalently one can use all derivatives at zero for an analytic regulated functional.

The free microscopic parameter varied here multiplies a local dimension-three operator. The construction does not assume any freely adjustable gluonic coefficient. The question is whether the low-energy theory can discard the heavy phase once the heavy field is gone.

## Exact threshold test

Write the heavy mass as $m e^{i\alpha\gamma_5}$ with $m>0$, choosing the index sign $n_+-n_-=Q$ in the convention of the question. The ratio of determinants for two phases follows by pairing the nonzero modes of the anti-Hermitian massless Dirac operator. Each pair contributes
$$
 \det\begin{pmatrix} m e^{i\alpha}&i\lambda\\ i\lambda&m e^{-i\alpha}\end{pmatrix}=m^2+\lambda^2 .
$$
The zero modes supply $m^{n_++n_-}e^{i\alpha Q}$. With a fixed positive-real-mass reference measure and an index-preserving prescription this gives
$$
 \frac{\det(D+m e^{i\alpha\gamma_5})}{\det(D+m)}= e^{i\alpha Q}.
$$
The real determinant, including all ordinary coupling thresholds and irrelevant operators it induces, is identical across the family. The phase is exact even at finite $m$. It survives taking $m$ large at fixed matched low-energy gauge coupling. Rotating the light masses to positive values contributes $\arg\det M$ in the same convention. With $\theta_{\rm UV}$ fixed this gives
$$
 \varphi=\bar\theta_{\rm light}=\theta_{\rm UV}+\arg\det M+\alpha\pmod{2\pi}
$$
in pure vectorlike matching. A counterterm $-\alpha Q$ in the phase would change the stipulated UV family.

To see **necessity**, let $a_n$ be the fixed-sector integrals with all masses positive and zero angle, including the common heavy modulus. For a constant probe one has
$$
 G_\varphi(j)=\frac{\sum_n a_n e^{in(\varphi+j)}}{\sum_n a_n e^{in\varphi}},\qquad
 \frac{\widehat G_\varphi(1)}{\widehat G_\varphi(0)}
 =\frac{a_1}{a_0} e^{i\varphi} .
$$
Use Fourier coefficients with kernel $e^{-inj}$. Take nonvanishing normalizations, in particular near zero. In this vectorlike setting $a_0,a_1>0$ with a regulator supporting both sectors. Positive masses remove zero-mode suppression to zero, and the positive determinant and gauge measure give a positive integral over each nonempty sector of positive measure. One can represent a unit bundle by a winding-one clutching function on the boundary of an embedded ball and use a smooth connection on it. No dilute gas approximation or classical minimum on the torus is needed.

Consequently two UV theories with identical phase-blind data give different **normalized** functionals. Even a derivative at zero separates small phases since
$$
 \left.\partial_\varphi\partial_j\log G_\varphi(j)\right|_{\varphi=j=0}
 =-\operatorname{Var}_0(Q)<0 .
$$
The one-point density is the integrated response divided by the volume by translation invariance. For an infinite-volume local version assume differentiability through second order with convergence of these derivatives and strictly positive limiting susceptibility. Then the density response persists. The finite-volume matching conclusion needs neither this dynamical input nor a proof of a mass gap. In particular, the argument does not exchange a fixed-sector infinite-volume limit with the sector sum.

A fixed-zero light theory with the same measure and light parameters has a single such functional and fails this test. Coding the heavy phase into a constant offset of $J$, a mass phase or a vacuum boundary character carries precisely the missing datum, even if it is never called a coupling. For a single completely specified UV point the datum is **predicted** by matching. Its independence is relative to the remaining low-energy inputs over the family.

## General criterion and clustering

More generally, on a fiber of UV completions over fixed other data let only the sector phase vary. Put $S=\{n:a_n\ne0\}$ and let $d$ generate the subgroup of $\mathbb Z$ spanned by all differences in $S$. Ratios of Fourier coefficients show that two angles give identical normalized probes exactly when $d(\varphi-\varphi')=0\bmod 2\pi$. Indeed the phase ratio must be constant on $S$, which also suffices. For one sector $d=0$. For full support $d=1$. Thus the phase is needed precisely when the allowed UV fiber has nonconstant image in the resulting quotient circle, with the quotient a point for $d=0$. In the vectorlike case absent sectors are genuinely absent from the measure. In more general theories apply the comparison also to insertions if sector integrals can vanish by cancellation.

Cluster decomposition by itself does not select a nontrivial angle. Even strengthening it to multiplicativity of an extra normalized sector weight for gluing independent charge contributions gives $w(n+m)=w(n)w(m)$, $w(0)=1$. Reflection conjugacy gives $w(-n)=w(n)^*$, hence $w(n)=e^{in\theta}$. This admits $w=1$. Ordinary clustering of local observables alone need not imply this gluing postulate. In a family of clustering pure phases, a classical mixture of phases distinguishable by a local expectation fails clustering by the variance of that expectation. This fact does not exclude the pure zero-angle choice. A UV constraint fixing the total phase removes the need for an adjustable light input.

## Weak matching

One can keep the SM weak interactions fixed, including their CP phase, throughout the heavy determinant comparison. Take the new heavy field to be a weak singlet with hypercharge zero and a conserved heavy number, with product gauge group. Use $Y_u,Y_d$ in a common basis and a real Higgs vacuum expectation value. Conventional weak data depend on the left squares $Y_iY_i^\dagger$ and contain the rephasing-invariant quartet
$$
 J_{\rm CKM}={\rm Im}\left(V_{ud}V_{cs}V_{us}^*V_{cd}^*\right).
$$
They cannot determine the strong invariant. For example multiplying one right-handed Yukawa column by $e^{i\delta}$ preserves both left squares, including a nonzero quartet, and changes $\arg\det(Y_uY_d)$ by $\delta$. When used as a mere change of variables the anomalous shift of the gluonic phase compensates. When varied at fixed measure and fixed gluonic phase these are distinct inputs. This supplies a second realization of the freedom even without the extra heavy field, in the usual SM sector convention with no independent observable Abelian background flux in this rephasing test.

In a fixed renormalization convention weak running and threshold matching transport the boundary value $\theta_{\rm UV}+\arg\det(Y_uY_d)+\alpha$ and generate other CP-odd Wilson coefficients. Infinitesimally the angle change includes $\delta\theta+{\rm Im\,tr}(Y_u^{-1}\delta Y_u+Y_d^{-1}\delta Y_d)$, with heavy mass phases transferred on removal. Weak matching fixes changes for specified UV data. It cannot fix the boundary value from the quartet. The heavy determinant ratio holds configuration by configuration even with the weak sector present. The Fourier test then only needs nonzero sectors, with no positivity claim for a chiral determinant. This conclusion is independent of the disputed size or even presence of particular logarithmic weak contributions.
