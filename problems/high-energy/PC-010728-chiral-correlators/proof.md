# A source-compatible double copy of flat-space chiral correlators

## A correlator double copy with a fixed representation

There is a consistent interacting example in flat four dimensions. Take self-dual Yang–Mills in its first-order, two-field version and the corresponding chiral gravity theory. Use the same helicity on the two copies of each half-edge. Keep source positions or arbitrary **off-shell** source momenta, and allow no external particles at all. The result is a correlator of gauge-fixed gravitational components, one of which is an exact Riemann component. I give the operator dictionary, the off-shell rule including color-singlet source vertices, and a proof by source expansion.

This definition acts on a specified Wick-graph representation, before color sums or integration. It is not intended as a map of numerical integrated functions or of arbitrary generalized-gauge representatives. The question asks for a consistent definition and gravitational identification. The scope here is a family of composite operators in an interacting chiral gauge theory. Extension to both interactions of ordinary Yang–Mills or to arbitrary trace words is not assumed.

## Two source-compatible fields

Use complex null coordinates $x_1,x_2,z_1,z_2$ with flat metric $2\sum_i dx_i dz_i$. The Lorentzian contour can be taken as $x_1=u,z_1=v,x_2=w,z_2=-\bar w$ for real null coordinates $u,v$ and transverse complex coordinate $w$. Use complex chiral fields in perturbation theory. Put $\partial_i=\partial_{x_i}$ and $\mathcal D=\sum_i\partial_i\partial_{z_i}$. In an orthonormal adjoint basis take the first-order density
\[
 B_0\cdot F_{x_1 x_2}+B_1\cdot(F_{x_1 z_1}+F_{x_2 z_2})
                   -B_2\cdot F_{z_1 z_2}.
\]
These are the three chiral constraints, with gauge coupling in the commutator. Use the two local covariant letters
\[
 b=B_2,\qquad f=F_{x_1 z_2},
\]
and the three gauge-invariant insertions $O_{bb}=b\cdot b/2,\ O_{bf}=b\cdot f,\ O_{ff}=f\cdot f/2$. The dot contracts the adjoint indices at the same spacetime point. These polarized operators may be normal ordered in the specified gauge, or defined by the regulated bare source expansion below.

In axial gauge $A_{x_1}=0$ integrate out $B_0$ and then $B_1$. The first constraint sets $A_{x_2}=0$ and the second gives
\[
 A_{z_1}=\partial_2\phi,\qquad A_{z_2}=-\partial_1\phi .
\]
Fix homogeneous integration modes by a common axial inverse and flat reference frame at the boundary, equivalently work on the perturbative patch with these zero modes excluded. All determinants are constant: axial differentiation, the first constraint's $\partial_1$, and the linear divergence constraint and its parametrization. Crucially the three insertions contain **neither** eliminated multiplier, so the same reduction is valid at nonzero sources. With $\bar\phi$ an independent field,
\[
 b=\bar\phi,\quad f=-\partial_1^2\phi,\qquad
 S_{\rm YM}=\int\bar\phi\cdot
 \left(\mathcal D\phi-g[\partial_1\phi,\partial_2\phi]\right).
\]
Signs follow from $F_{z_1z_2}=-\mathcal D\phi+g[\partial_1\phi,\partial_2\phi]$. Thus no nonlinear source vertex or source-dependent Jacobian has been suppressed.

## Rule on sourced graphs

Label the insertion points and distinguish the two incident slots before dividing by the usual identical-particle factors. Use one common routing including all loop momenta. A propagator connects $\phi$ to $\bar\phi$ only. Apart from the common propagator and action phases, a cubic vertex with incoming $\phi$ momenta $p,q$ has factor
\[
 g f^{abc}X(p,q),\qquad X(p,q)=p_1q_2-p_2q_1 .
\]
This antisymmetric numerator satisfies Jacobi off shell by bilinearity. Each source vertex has the invariant metric $\delta^{ab}$ and a factor $p_1^2$ for every $f$ slot. The $b$ slot contributes one.

Pair identical decorated graphs. Multiply the stripped momentum polynomials from the two gauge copies, including the factors at the marked slots. Use one propagator per edge, one integration per independent momentum and one symmetry factor. At each bulk vertex replace $g f^{abc}$ in the first copy by $-\kappa X(p,q)$ of the second, so the factor is $-\kappa X^2$. The sign is the convention for the gravitational coupling. At every two-slot singlet strip the invariant metric once, with no new momentum factor besides the product of the two slot factors. Equivalently glue matching slots at that vertex with scalar weight one. This last instruction is essential for a correlator. The sources inject arbitrary momenta, so they are not translationally invariant inner products on a kinematic Lie algebra.

The operation is on the decorated Wick expansion with its invariant tensors left uncontracted until the replacement. One must not first replace a color loop by a group dimension, drop a graph by a group-specific trace relation or impose extra source Jacobi moves. Slot permutations and reversal of cubic orientation are harmless because the stripped factors multiply in pairs. Momentum rerouting just changes variables in the matched integral. The usual Jacobi property is required at the bulk vertices only. This prescription fixes the possible source-representation ambiguity explicitly.

## Identification of the gravitational theory and operators

Define the chiral gravity path integral in Plebański light-cone variables $\Phi,\bar\Phi$, both independent, with flat perturbative measure and action
\[
 S_{\rm G}=\int\bar\Phi\left(\mathcal D\Phi-\kappa
 \det(\partial_i\partial_j\Phi)\right).
\]
This is the multiplier formulation of the second heavenly equation. To fix conventions put $h=\operatorname{cof}(\partial_i\partial_j\Phi)$ and
\[
 ds^2=2dx_i dz_i+2\kappa h_{ij}dz_i dz_j .
\]
The inverse in $(x,z)$ blocks is $\left(\begin{smallmatrix}-2\kappa h&I\\I&0\end{smallmatrix}\right)$. Since $\partial_i h_{ij}=0$, substitution in the Ricci formula gives only
\[
 R_{z_a z_b}=-2\kappa\,\epsilon_{ai}\epsilon_{bj}
 \partial_i\partial_j(\mathcal D\Phi-\kappa\det\partial\partial\Phi).
\]
In particular the constraint produces vacuum metrics. The mixed curvature is even simpler,
\[
 R_{x_i z_a x_j z_b}=-\kappa\partial_i\partial_j h_{ab},\qquad
 -R_{x_1 z_2 x_1 z_2}/\kappa=\partial_1^4\Phi .
\]
The convention is $R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\cdots$. There is no perturbative truncation in these identities. The second field $\bar\Phi$ is the opposite-helicity multiplier, not a second metric.

Use precisely this coordinate gauge, excluding residual transformations by the same reference frame and homogeneous-mode prescription at infinity. Define the gravitational letters and insertions by
\[
 b_G=\bar\Phi,\qquad f_G=-R_{x_1 z_2 x_1 z_2}/\kappa,\qquad
 O^G_{bb}=b_G^2/2,\quad O^G_{bf}=b_G f_G,\quad O^G_{ff}=f_G^2/2 .
\]
No additional line dressing is inserted. The coordinates and frame are part of the observable prescription. In a different coordinate system the geometry would first have to be returned to this gauge, a nonlocal operation. No local diffeomorphism-invariant field at a bare coordinate is claimed.

## Proof and off-shell examples

The polarized determinant evaluated on two plane waves is $X(p,q)^2$ since
$\det(pp^T+qq^T)=(p_1q_2-p_2q_1)^2$ on the two distinguished components. Hence the gravity cubic is exactly the paired bulk vertex. The kinetic operator still connects only unlike fields. The letter $f_G$ has symbol $p_1^4$, which is the product of the two gauge-letter symbols, and $b_G$ has symbol one. The factors of two from repeated identical letters are the same in each Wick expansion because the pairing is of labeled slots followed by a single quotient by relabelings. Consequently **every** connected contraction contributing to the indicated gravity source functional occurs with precisely the paired integrand. Conversely deleting one copy of the momentum factors from such a graph and restoring the invariant tensors gives its gauge template. This proves the rule at arbitrary insertion number and perturbative order, including disconnected products by exponentiation.

For a noncontact check consider three $O_{bf}$ insertions with general incoming $k_1+k_2+k_3=0$, all $k_i^2\ne0$. At zero bulk vertices put $l_1=l,\ l_2=l+k_1,\ l_3=l-k_3$ and let $\Delta(l)$ denote the mixed Feynman inverse of $\mathcal D$. The two cycles coincide after routing. The stripped correlator per cycle and the doubled result including both cycles are
\[
 \int\frac{d^4l}{(2\pi)^4}\prod_{a=1}^3 l_{a,1}^{\,2}\Delta(l_a),
 \qquad
 2\int\frac{d^4l}{(2\pi)^4}\prod_{a=1}^3 l_{a,1}^{\,4}\Delta(l_a).
\]
The unstripped gauge color is $\dim\mathfrak g$ per cycle. Direct gravity Wick contraction gives the second expression. At distinct non-null separations the gravity answer is equivalently twice the product around the triangle of $\partial_1^4\Delta(x_i-x_j)$, generically nonzero since the massless propagator is proportional to $1/(x-z)^2$ in separation notation. This is a composite correlator with a loop integration even though no bulk interaction was used.

There are also genuine bulk interactions. For $O_{bb},O_{bb},O_{ff}$ the slot count requires two cubic vertices. In one contraction each bulk vertex takes one line from each insertion. At the first vertex let the two momenta from the $bb$ insertions be $p,q$, and at the second $p',q'$. The lines to the $ff$ insertion carry $r=-p-q$ and $r'=-p'-q'$. The gauge numerator up to its coupling and nonzero color factor $f^{abc}f^{abc}$ is $X(p,q)X(p',q')r_1^2(r'_1)^2$. Its paired numerator is $X(p,q)^2 X(p',q')^2 r_1^4(r'_1)^4$, multiplying the same six propagators. This checks a nonzero interaction integrand directly. No source has been put on shell.

The precise quantum statement is equality of bare regulated graph functionals. For example fix a common finite Fourier regulator on the reduced variables and a common Feynman prescription, or insert identical smooth line cutoffs **once per edge** after forming the product. Coincident composite insertions then have a specified meaning. If extending the distributions by local ultraviolet subtractions, a scheme is part of the definition. One may perform the same forest operation on the paired graph and on the corresponding gravitational graph after pairing, with the gravitational subtraction degrees and fixed nonexceptional subtraction data. This does not assert that squaring renormalized gauge functions commutes with subtractions. No cancellation of the known quantum integrability anomalies of chiral theories is assumed.
