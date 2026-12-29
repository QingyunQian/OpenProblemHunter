# A double copy of open gluon numerators with a spin-connection background

## Answer and level of the copy

There is a same-geometry prescription if one uses **unintegrated gluon graph data with open indices**. It has two ingredients.

* The local rule pairs two marked three-gluon numerators and two four-gluon contact numerators. There is an auxiliary, algebraically sewn index pair. Eliminating it generates all contact terms.
* For propagation, let a gluon carry the second vector index as colour in the presence of a specified non-Abelian background. A symmetric projection, scalar shift of the resolvent and trace map then give the metric propagator. In particular the Weyl-curvature mixing is already in the gluon propagator.

This is a double copy at the level of graph building blocks, with a specified off-shell representative. It makes no claim that integrated on-shell partial amplitudes on the curved space suffice, that there is a curved BCJ gauge, or that a flat-space colour background can be found for every metric. In particular, no multiplication of position-space distributional propagators is involved. The background is never expanded about flat space.

The construction applies in dimension $d>2$ wherever the requested perturbative observable is defined. First take pure Einstein gravity with cosmological constant $\Lambda$ and arbitrary exact background $\bar g$ solving the equations. Boundary conditions, state, coupling and local renormalization choices must be specified as for the observable itself. The extension and necessary extra information for matter are given below.

## Gluon data

Choose a background orthonormal coframe $\bar e$, using patches if necessary, with frame metric $\eta$. Curvature conventions are $[\nabla_\mu,\nabla_\nu]v^\alpha=R^\alpha{}_{\beta\mu\nu}v^\beta$. Use the frame connection $\bar\omega$ as background gauge field, valued in the orthogonal Lie algebra with **one additional spacelike direction** denoted by $*$. Embed it diagonally as the ordinary frame block, with zero mixed components. This is a genuine Yang–Mills solution: its field strength in the frame block is $\bar R_{\mu\nu}{}^{ab}$ and the contracted Bianchi identity gives $\bar D^\mu\bar R_{\mu\nu}{}^{ab}=0$ since $\overline{\mathrm{Ric}}=\lambda\bar g$, $\lambda=2\Lambda/(d-2)$. A complexified colour algebra suffices in Lorentz signature. This auxiliary gauge system need not be a unitary compact-colour theory. It is used for graph data.

Use the two-point background-field Green kernel in Feynman gauge, with its indices open, including its inverse operator or equivalently the spectral parameter. For the vertices use two copies of ordinary minimally coupled Yang–Mills, in the representative obtained by expanding $-F^2/4$ before any integration by parts. Read one set of polarization indices in the tangent space and the other in its orthonormal frame. Couplings, colour factors and common factors of $i$ are stripped. The two local numerators needed are
\[
 X(u,v)^{ij}=u^i v^j-u^j v^i,\qquad
 Y(u,v,w,t)=(u\cdot w)(v\cdot t)-(u\cdot t)(v\cdot w).
\]
In detail, the part of the three-gluon integrand differentiated on the third leg $w$ is $X(u,v)^{ij}D_i w_j$, up to the orientation sign fixed here. The other two terms are its cyclic images. Thus $X$ is the derivative symbol of a **marked** three-point numerator with two slots left open. In a first-order Yang–Mills implementation it is the ordinary coupling of two vectors to the auxiliary field strength. $Y=X(u,v)^{ij}w_i t_j$ is the four-gluon contact accompanying the colour channel $f^{12c}f^{34c}$, with signs oriented consistently. These identifications follow by taking the cross term and the commutator square in $(D A-D A+[A,A])^2$, respectively. They specify the required scattering input even in position space. Generalized gauge transformations of the individual integrands must be undone before applying this rule.

## Pairing and sewing

Tensor together two vector slots, writing $Q^{\mu a}=\sum_i u_i^\mu v_i^a$ for a sum of left and right polarizations. Use the following bilinear current, extended linearly on each paired leg:
\[
 B(U,V)^{\mu\nu ab}=
 \sum_{i,j}X_L(u_i,u'_j)^{\mu\nu}X_R(v_i,v'_j)^{ab},
 \qquad U=\sum_i u_i\otimes v_i,\quad V=\sum_j u'_j\otimes v'_j.
\]
Let $B=B(Q,Q)$ and introduce a one-form $W_{\mu ab}=-W_{\mu ba}$ with no independent external states. The following is a generating rule for vertex factors. Integrate with the fixed measure $\sqrt{|\bar g|}\,d^dx$ and the common normalization $2/\kappa^2$:
\[
 \boxed{
 \frac14 B^{\mu\nu ab}\bar F_{\mu\nu ab}
 +\frac12 B^{\mu\nu ab}\bar D_\mu W_{\nu ab}
 -\frac12 B^{\mu\nu ab}W_{\mu ac}W_{\nu bd}\eta^{cd}
 -2\Lambda\,\rho(Q) .\ }                                      \tag{1}
\]
Here $\bar F$ is the frame block of the gauge field strength, $\bar D$ acts on all slots and
\[
 \rho(Q)=\left[\det(Q\bar Q^{-1})\right]^{2/(d-2)},\qquad
 \bar Q^{\mu a}=\bar e^{\mu a}
\]
with inverse frame and raised frame index in the last expression. Take the branch through one. The volume factor is a specified algebraic cosmological contact. Expand about $(\bar Q,0)$.

In the three-leg pairing the left derivative acts on the left leg of $W$, while its antisymmetric right pair saturates the right open symbol. Covariant differentiation includes the transport of this pair. The four-leg rule is **exactly** $-Y_LY_R/2$ with one extra index contracted. Indeed decompose $W_{\mu ac}=\sum_r w_{r\mu}t_{ra}s_{rc}$, project to antisymmetry in $a,c$, and use $w_r,w_{r'}$ as the last two left legs, $t_r,t_{r'}$ as the last two right legs and $s_r\cdot s_{r'}$ as the spectator contraction. Multilinearity removes all dependence on decompositions. The first rule pairs the two open symbols against the background field strength. The minus sign of the fourth-order pairing is the reversal of one antisymmetric index pair. Thus only paired YM numerators, the background and the indicated algebraic operations enter the two-derivative interaction. One can compute every coefficient without computing a metric vertex first.

Integrate the middle derivative by parts in the bulk and solve the linear algebraic equation for $W$ at the given $Q$. Keep the surface term if using integration by parts. In a graph implementation this is just a local inverse and its insertions. There is no second massless propagator for $W$. Use the symmetric frame gauge. For metric sources or metric external legs $h$ the exact algebraic substitution is
\[
 Q=\det(1+H)^{1/4}(1+H)^{-1/2}\bar Q,\qquad
 H^\mu{}_\nu=\bar g^{\mu\alpha}h_{\alpha\nu}.
\]
It removes independent antisymmetric polarizations and fixes all source contact terms for the additive metric parametrization. A different source, such as the exponential one below, requires composition with its own algebraic map.

### Proof of the complete vertex rule

Expanding the two $X$'s gives
\[
 B^{\mu\nu ab}=2(Q^{\mu a}Q^{\nu b}-Q^{\mu b}Q^{\nu a}).
\]
Therefore the first three terms of (1) are
\[
 Q^{\mu a}Q^{\nu b}
 \big(\bar F_{\mu\nu ab}+2\bar D_{[\mu}W_{\nu]ab}
 +2W_{[\mu a}{}^c W_{\nu]cb}\big)
 =Q^{\mu a}Q^{\nu b}F_{\mu\nu ab}(\bar\omega+W).
\]
Set $E^{\mu a}=\rho^{-1/2}Q^{\mu a}$ and take the inverse coframe. Determinants give $\sqrt{|g|}/\sqrt{|\bar g|}=\rho$ for $g^{\mu\nu}=E^{\mu a} E^{\nu b}\eta_{ab}$. This proves that the paired expression is the first-order Einstein–Cartan density with cosmological term.

For completeness the connection equation is $D_\mu(\sqrt{|g|}E^{[\mu a}E^{\nu]b})=0$. In frame components it is vanishing torsion up to its two vector traces, of the form $T^c{}_{ab}+\delta^c_a T^d{}_{bd}-\delta^c_b T^d{}_{ad}=0$. Contraction gives $(d-2)T^d{}_{ad}=0$, so the connection is the torsion-free metric connection. This proves invertibility of the auxiliary algebraic equation for nondegenerate $Q$. Substitution gives exactly $\sqrt{|g|}(R-2\Lambda)$. This use of the Palatini identity proves the pairing at every multiplicity, including all contact terms generated by eliminating $W$. The construction is tensorial on overlapping frame patches.

## Exact lines and observable

The mixed generators $J_{a*}$ transform as a vector under the frame block. The two-point problem separates this colour sector because the background has no mixed component. Lower the mixed colour index and convert it to a second spacetime index with $\bar e$. Write $\mathcal S$ for projection onto the symmetric part. The Yang–Mills operator on this channel is
\[
 (K_{\rm YM} a)_{\nu\beta}
 =\bar\nabla^2 a_{\nu\beta}-\bar R_\nu{}^\mu a_{\mu\beta}
 +2\bar R_{\nu\mu\beta\gamma}a^{\mu\gamma}.
\]
Indeed, variation of $D^\mu F_{\mu\nu}$ and cancellation of the gradient of the divergence in background Feynman gauge give the Ricci term and $-2[\bar F_{\mu\nu},a^\mu]$. In the indicated vector representation the latter is $-2\bar R_{\beta\gamma\mu\nu}a^{\mu\gamma}$, as required. The two terms from commuting derivatives and varying the covariant divergence are both needed. This is why a trivial colour background generally gives the wrong tail.

On an Einstein space $K_{\rm YM}$ commutes with $\mathcal S$. Set $P h=h-\bar g\,{\rm tr}(h)/2$, $P^{-1}b=b-\bar g\,{\rm tr}(b)/(d-2)$. For harmonic gauge $F_\nu=\bar\nabla^\mu(P h)_{\mu\nu}$, variation of the Ricci tensor gives
\[
 \delta R_{\mu\nu}
 =\bar\nabla_{(\mu}F_{\nu)}
 -\tfrac12\bar\nabla^2 h_{\mu\nu}
 -\bar R_{\mu\alpha\nu\beta}h^{\alpha\beta}
 +\lambda h_{\mu\nu}.
\]
Trace and vary the cosmological Einstein tensor, cancelling the two $F$ terms by gauge fixing. The resulting **equation** operator is
\[
 \mathcal E'=-\tfrac12 P\big(\bar\nabla^2+2\bar R\cdot\big),\qquad
 (\mathcal E')^{-1}=-2\,\mathcal S(K_{\rm YM}+\lambda)^{-1}\mathcal S\,P^{-1}.
                                                               \tag{2}
\]
The trace map commutes since contraction of the curvature action is $\lambda\,{\rm tr}$. In particular (2) preserves the full Weyl term. For the action with covariant metric variable and prefactor $2/\kappa^2$, the Hessian is $-2\mathcal E'/\kappa^2$ in the background pairing. Apply that normalization and the chosen contour factor to internal lines.

If the supplied gluon Green kernel is $G_{\rm YM}$ at zero spectral shift, use $(1+\lambda G_{\rm YM})^{-1}G_{\rm YM}$ with the same boundary prescription. This identity is an inverse problem, with no small-$\lambda$ expansion. More generally a parametrix with different boundary data must be corrected by homogeneous solutions to impose the specified data on the symmetric sector. Use a common domain preserving the projection or form the projected differential operator first and impose the physical boundary problem on it. The quotient by residual gauge modes, treatment of physical zero modes and choice of in/out, Euclidean-regular or wavefunction contour are part of the definition of the intended Green kernel. No uniqueness of a vacuum on an arbitrary spacetime follows from the copy.

External polarizations are sums of paired vector polarizations with physical symmetric trace-free projection wherever a radiation basis exists. For example on a Ricci-flat exterior a transverse traceless external mode is directly a mixed-colour gluon mode with the stated symmetry. In the general case use Poisson kernels or residues of (2) with physical boundary sources. These are dressed modes. They need not be products of two independent free wavefunctions at the same point.

Now sum connected trees using (1), eliminating $W$, and (2), or solve the sourced field equation recursively with those same vertices and line. Use the metric Dirichlet boundary term $2\int\sqrt{|\gamma|}\,\epsilon K$ in the same normalization for a non-null Dirichlet boundary, with outward normal of squared norm $\epsilon$. Use the prescribed local subtractions for a renormalized boundary observable. Take residues for scattering, or differentiate the on-shell functional with respect to the stated boundary sources. At every order the inhomogeneous source agrees by (1), and the Green problem agrees by (2). Induction gives equality of the complete tree observables. The standard flat tree results therefore follow in the flat limit without a claim of graph-by-graph identity in a BCJ gauge.

At loop level the prescription also supplies the pure metric vertices of the **regulated EFT**. Eliminate $W$ before quantizing, choose the additive metric variable and its measure and use the same diffeomorphism gauge fixing and Faddeev–Popov determinant as in metric perturbation theory. Explicitly, in the above linear harmonic gauge the determinant is of $\xi\mapsto F(\mathcal L_\xi(\bar g+h))$; this fixes the ghost vertices, and its free operator is $\bar\nabla^2+\lambda$ on vectors. The latter is a $2\lambda$ shift of the ordinary spectator-colour gluon Feynman operator $\bar\nabla^2-\lambda$, available by adding a commuting colour factor. The frame gauge was solved algebraically. Integrating an independent auxiliary field with a flat functional measure would instead introduce a local determinant. The prescribed elimination avoids that error. Equality of the gauge-fixed action and measure proves equality order by order with a common regulator and EFT counterterm coefficients. This is a sewing prescription with ordinary gauge completion. It does not infer Wilson coefficients or a UV completion from Yang–Mills amplitudes.

## Matter and the limit of what background data can determine

If the prescribed metric is supported by specified dynamical matter, the spin connection is generally a **sourced** Yang–Mills background. Use source $\bar D^\mu\bar R_{\mu\nu}$ in the frame block, or the ordinary background-field expansion with the tadpole subtracted. The quadratic and higher gluon kernels are the fixed-background ones. The pairing (1) is pointwise and did not use the vacuum Einstein equation. Add the specified matter generating action evaluated at $g^{\mu\nu}=\rho^{-1}Q^{\mu a}Q^{\nu b}\eta_{ab}$, including its fluctuations or, equivalently, its integrated-out response with the appropriate state. The total tadpole cancels on a solution. Include the matter sector after auxiliary elimination for the usual torsion-free Einstein–matter theory.

For precision, on the symmetric sector let $K_0$ denote $\mathcal S K_{\rm YM}\mathcal S$ with a chosen invertible reference boundary prescription, allowing a reference shift if necessary. Compute the gauge-fixed Hessian blocks $A,B,C,D$ in metric and matter variables by differentiating (1) and the supplied response, with $W$ already eliminated. For the metric block use reference operator $A_0=P K_0/\kappa^2$. Its inverse can equally be obtained by adding the off-diagonal projection corrections to the full mixed-colour operator to make it block diagonal before inversion. The metric line is
\[
 [1+A_0^{-1}(A-A_0-B D^{-1}C)]^{-1} A_0^{-1},
\]
with the full coupled inverse used if individual blocks have zero modes. This prescribes the extra dressing, including matter exchange. It can be as hard as a coupled wave problem. The pure two-derivative metric interaction still uses the same paired numerators.

Extra response data here are necessary. For example pure Einstein gravity and the theory with an additional massive scalar with vanishing classical profile have the same vacuum Einstein background and the same specified spin-background gluon data. The scalar loop adds a two-scalar threshold in graviton scattering. Even at tree level, if general matter EFT couplings are allowed, a term $\alpha\phi C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}$ preserves $\phi=0$ on a conformally flat vacuum but adds scalar exchange between pairs of linearized Weyl tensors. Its residue can be varied continuously. Thus no rule given only the metric and universal pure-gluon data can predict all theories with unspecified matter. This ambiguity is separate from the curved double copy of the Einstein part.

## Nonlinear observable test

Use Euclidean $\mathrm{AdS}_4$ of radius $L$. Compute the mixed coefficient of three independent transverse traceless boundary sources in the **exponential** metric convention
\[
 ds^2=\frac{L^2}{z^2}\left(dz^2+(e^\gamma)_{ij}dx^i dx^j\right),
 \qquad
 \gamma=\sum_{r=1}^3 c_r p_r (1+k_r z)e^{-k_r z+i\mathbf k_r\cdot\mathbf x}.
\]
Use the positive bulk functional in (1), drop its overall coupling and the momentum delta, and take the finite part with no added finite counterterm. The sign of a generating functional defined with a further minus sign reverses accordingly. Choose the momenta and polarizations as
\[
 \mathbf k_1=(3,0,0),\quad\mathbf k_2=(0,4,0),\quad
 \mathbf k_3=(-3,-4,0),\quad k_r=|\mathbf k_r|,
\]
\[
 p_1=\operatorname{diag}(0,1,-1),\quad
 p_2=\operatorname{diag}(1,0,-1),\quad
 p_3=\begin{pmatrix}16&-12&0\\-12&9&0\\0&0&-25\end{pmatrix}.
\]
The radial equation from (2) is $H''-2H'/z-k_r^2H=0$ with unit boundary value and regular interior. The functions displayed are its solutions. At cubic order only the linear modes are needed, by stationarity of the quadratic action for variations vanishing at fixed source. In particular no lapse or shift correction of second order contributes.

With the Dirichlet term included, the radial decomposition of the curvature action leaves the intrinsic slice curvature and terms in the volume and extrinsic curvature. The volume of $e^\gamma$ is one, and $\operatorname{tr}(e^{-\gamma}\partial_z e^\gamma)=0$. The quadratic trace of $e^{-\gamma}\partial_z e^\gamma$ has no cubic term since its cubic part is proportional to $\operatorname{tr}(\gamma'[\gamma',\gamma])$. Thus the only cubic contribution is the intrinsic curvature of the unit-determinant slice, multiplied by $L^2/z^2$. This permits testing (1) on the slice with $Q=e^{-\gamma/2}$, zero intrinsic background connection and
\[
 W^{(1)}_{iab}=\tfrac12(\partial_b\gamma_{ia}-\partial_a\gamma_{ib}).
\]
The displayed $W^{(1)}$ solves the linearized algebraic equation, so corrections to it affect the stationary value only at fourth order. This evaluation is equivalent to first using the bulk pairing and the radial decomposition, since the slice has its own identical intrinsic Palatini identity.

Here is the independent comparison implemented by the verifier, with all permutations of the three sources and the Fourier factors $i$ included.

| Contribution to the coefficient of $c_1c_2c_3$ on a slice, radial profiles stripped | Value |
|---|---:|
| Paired three-point symbols, $B\,\partial W/2$ | $625/2$ |
| Paired four-gluon contacts, $-B\,W W/2$ | $769/2$ |
| Sum | $697$ |
| Independent metric contraction $g^{ij}\Gamma^k{}_{i\ell}\Gamma^\ell{}_{jk}$ with $g=e^\gamma$ | $697$ |

The metric formula follows by spatial integration by parts with $\Gamma^i{}_{ij}=0$. For example its cubic term is the sum of $-\gamma^{ij}{\rm tr}(\Gamma_i^{(1)}\Gamma_j^{(1)})$ and $2\delta^{ij}{\rm tr}(\Gamma_i^{(1)}\Gamma_j^{(2)})$. The two calculations use different tensors.

Finally, with $K=\sum k_r=12$, $\sigma_2=\sum_{r<s}k_rk_s=47$, $\sigma_3=k_1k_2k_3=60$, the finite part of the radial integral after subtracting $1/\epsilon$ is
\[
 \operatorname{FP}\int_\epsilon^\infty
 \frac{e^{-Kz}}{z^2}\prod_r(1+k_r z)\,dz
 =-K+\frac{\sigma_2}{K}+\frac{\sigma_3}{K^2}=-\frac{23}{3}.
\]
The stripped cubic boundary coefficient is therefore **$-16031\,L^2/3$**. The independent test of the curvature term in (2) uses the product of two equal unit two-spheres. It is Einstein with nonzero Weyl curvature. All symmetric basis tensors obey the required shift and trace relation on that example.

The test concerns one nonzero boundary observable and a separate operator check. Generality comes from the vertex and propagator identities, not extrapolation from a maximally symmetric test.
