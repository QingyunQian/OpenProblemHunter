# A cut-calibrated orbital completion of the anti-holomorphic Bramson charge

## What survives the limit

Use $G=c=1$, signature $(-+++)$, a fixed smooth Bondi cut and a marked Bondi tetrad. Assume the smooth large-sphere expansions in the spinorial problem. Denote the Dougan–Mason four-momentum by $P_r=(E_r,\mathbf p_r)$. Convert the anti-holomorphic Bramson spinor and its conjugate into a real bivector $J_r$ in the matching spin frame. Set
$$
 K^i_r=J_r^{i0},\qquad j^i_r=\tfrac12\epsilon_{ijk}J_r^{jk},\qquad
 W_r=(\mathbf p_r\cdot\mathbf j_r,\ E_r\mathbf j_r-\mathbf K_r\times\mathbf p_r).
$$
This fixes the Pauli–Lubanski sign. Use the established large-sphere result of Szabados: $P_r\to P$ (Bondi momentum), $W_r\to W$ finitely and independently of the subleading basis ambiguity. If using a spin convention divided by mass, undo that division. In particular this construction uses the product at *finite* radius, with the subleading momentum retained. A divergent term in $J_r$ can multiply a decaying term in $P_r$ to produce a finite answer.

For a fixed nonzero momentum the kernel of $J\mapsto *(P\wedge J)$ is precisely the three-dimensional orbital subspace $a\wedge P$. This follows by extending $P$ to a vector-space basis and inspecting exterior products. It does not require timelike $P$. Thus only a spin class is specified by the unambiguous limiting data. The raw integral is not literally spin only: it includes a generally divergent orbital representative and its finite part need not be invariant under the choice of spinor continuation. Neither the spin class nor two integrated charges with no marking can select the desired physical origin. Translating an origin changes no unmarked measurement on the same physical sphere.

## A boost moment read directly on the marked sphere

Here is one prescription for the missing three numbers. Besides the antiholomorphic spin-frame integrals use the **two-surface spin geometry**: the soldering form (hence the induced metric) and the tangential Sen spin connection. The reference cut is $u=u_*$ in the chosen Bondi system, and the angular marking has unit metric $\sigma$, derivative $D$ and direction cosines $n_i$. A prescribed nonconstant cut can first be made the constant reference cut by a Bondi supertranslation, which fixes the convention for the rotations used here. Take the marked Bondi luminosity spheres, with metric $\gamma_{AB}=r^2 h_{AB}$, and choose outgoing null $L$ by expansion $2/r$ and ingoing $\underline L$ by $g(L,\underline L)=-2$. Define
$$
 \zeta_A=\tfrac12 g(\nabla_A L,\underline L),\quad
 C^{(r)}=r(h-\sigma)^{\rm TF_\sigma}.
$$
For example in a spin dyad with $L=o\bar o$, write $\Delta_A o=\alpha_A o+\beta_A\iota$. Then $\zeta_A=-2\,{\rm Re}\,\alpha_A$. A change of spin phase has no effect. The boost is fixed by the expansion, not by an arbitrary rescaling of $o$. All inputs are on one two-surface.

Set
$$
 k_i(r)=\frac1{8\pi}\int_{S^2}D^A n_i
 \left[-r^2\zeta_A+\frac1{16}D_A|C^{(r)}|^2\right]d\Omega
 -u_* p_{r,i}. \tag{1}
$$
All angular contractions and the measure in (1) use the fixed unit sphere. This is a calibration by the classical gravitational boost charge. No isometric embedding or timelike rest-frame transformation is needed.

### Finiteness and normalization of (1)

Use the metric and angular aspect conventions of Chen et al., §2.1,
$$
 g=-UVdu^2-2Udu\,dr+r^2 h_{AB}(dx^A+W^A du)(dx^B+W^B du).
$$
The shift $W^A$ in this equation has angular indices and is unrelated to the Pauli–Lubanski vector. For smooth peeling data write $d_A=D^BC_{AB}$ and
$$
 h_{AB}=\sigma_{AB}+C_{AB}/r+O(r^{-2}),\quad
 U=1-|C|^2/(16r^2)+O(r^{-3}),
$$
$$
 W^A=\frac{d^A}{2r^2}
 +\frac{1}{r^3}\left(\frac23 N^A-\frac1{16}D^A|C|^2
 -\frac12 C^{AB}d_B\right)+O(r^{-4}).
$$
The $r^{-3}$ coefficient here **defines** the convention for $N$ also in electrovac. No vacuum evolution law for $N$ is used. The leading radial coefficients are unchanged by smooth Maxwell peeling: $F_{rA}=O(r^{-2}), F_{ur}=O(r^{-2}), F_{AB}=O(1)$ give $T_{rr}=O(r^{-6})$ and $T_{rA}=O(r^{-4})$. In the radial $rr$ equation the shear term is order $r^{-4}$, while in $rA$ the leading shift constraint is order $r^{-2}$. Equivalently the proof needs only these displayed leading expansions with differentiable remainders.

One has $L=\partial_r$, $\underline L=2U^{-1}(\partial_u-W^A\partial_A-V\partial_r/2)$. A single Christoffel computation gives
$$
 2U\zeta_A=-\partial_A U+r^2h_{AB}\partial_r W^B .
$$
Substitution yields
$$
 \zeta_A=-\frac{d_A}{2r}
 +\frac{-N_A+\tfrac18 D_A|C|^2+\tfrac14 C_{AB}d^B}{r^2}
 +O(r^{-3}).
$$
The dangerous integral $\int D^A n_i d_A$ vanishes by integration by parts since $D_A D_B n_i=-n_i\sigma_{AB}$ and $C$ is trace free. Therefore (1) tends to
$$
 k_i=\frac1{8\pi}\int D^A n_i
 \left[N_A-\tfrac14 C_{AB}d^B-\tfrac1{16}D_A|C|^2-u_* D_A m\right]d\Omega .
$$
Here $\int D n_i\cdot Dm=2\int n_i m$ and $p_i=(4\pi)^{-1}\int n_i m$. This checks exactly the classical boost convention of Eq. (1.3) of Chen et al., restoring their omitted $1/(8\pi)$. In electrovac we use its metric part as a gravitational prescription. We make no claim to the extra Maxwell potential charge of a particular combined diffeomorphism and large electromagnetic gauge generator.

## Finite-radius completion and translation law

For $E\ne0$ and all sufficiently large radii set
$$
 X_r^0=0,\quad \mathbf X_r=(\mathbf k(r)-\mathbf K_r)/E_r,
 \qquad \mathcal J_r=J_r+X_r\wedge P_r .
$$
Its boost and rotation components are exactly
$$
 \mathcal K_r=\mathbf k(r),\qquad
 \boldsymbol{\mathcal J}_r=
 \frac{\mathbf W_r+\mathbf k(r)\times\mathbf p_r}{E_r}. \tag{2}
$$
Thus the compensating term is purely orbital for every radius. It can be large and is fixed by (1), not by discarding the coefficient of $r$. All components of (2) converge. They are independent of changes of the subleading spin frame since the spin limit is independent, the momentum limit is unchanged and (1) uses the geometric dyad with its fixed normal scale. In particular if $\mathbf p=0$ the rotation is $\mathbf W/E$. For nonzero $\mathbf p$ the boost supplies the extra orbital rotation. No mass denominator is involved.

### Boost charge on a non-constant cut $u'=F(x')$

To derive the Poincaré translation law directly without adding a translation charge by rule, we define the boost charge on an arbitrary smooth cut $\mathcal S\subset\mathscr I^+$ that need **not** be $u'=\text{const}$ in a Bondi–Sachs system $(u',r',x'^A)$. Let $\mathcal S$ be given in $(u',r',x'^A)$ by the smooth graph $u'=F(x')$, and let $\mathcal N_{\mathcal S}$ be the unique outgoing null hypersurface meeting $\mathscr I^+$ at $\mathcal S$. Solving the eikonal condition $g'^{\mu\nu}\partial_\mu\hat u\,\partial_\nu\hat u=0$ with boundary data $\hat u|_{\mathscr I^+}=u'-F(x')$ gives $\mathcal N_{\mathcal S}=\{u'=F(x')+\tfrac1{2r'}|DF|^2+O(r'^{-2})\}$. Foliate $\mathcal N_{\mathcal S}$ near $\mathscr I^+$ by the Bondi luminosity spheres $\Sigma'_{r'}=\mathcal N_{\mathcal S}\cap\{r'=\text{const}\}$, with expansion-normalized outgoing null normal $L'$ ($\theta(L')=2/r'$), ingoing null normal $\underline L'$ ($g'(L',\underline L')=-2$), torsion one-form $\zeta'_A=\tfrac12 g'(\nabla'_A L',\underline L')$, induced shear $C'^{(r')}$, and cut derivative $\tilde D_A$.

In $(u',r',x'^A)$ the BMS boost generator along $e_i$ is $\xi'_i=(-u' n_i)\partial_{u'}+(D^A n_i)\partial_{A'}$. Restricting $\xi'_i$ to the cut $u'=F(x')$ and splitting it into a vector tangent to $\mathcal S$ minus a normal $\partial_{u'}$-component yields
$$
 \xi'_i\big|_{u'=F(x')}
 = \Big[(D^A n_i)\partial_{A'}+(D^A n_i)(D_A F)\partial_{u'}\Big]
 - \tau_i[F](x')\,\partial_{u'},
 \qquad
 \tau_i[F](x') \equiv F(x')\,n_i + (D^A n_i)(D_A F).
$$
Accordingly, we define the boost charge on the cut $u'=F(x')$ in $(u',r',x'^A)$ as the sum of the cut-tangent two-surface integral $G'_i(r')$ and the normal momentum pairing:
$$
 k'_i[F](r') =
 \underbrace{\frac1{8\pi}\int_{S^2} D^A n_i
 \left[-r'^2\zeta'_A+\frac1{16}\tilde D_A|C'^{(r')}|^2\right]d\Omega}_{G'_i(r')}
 \;-\;\frac1{4\pi}\int_{S^2}\tau_i[F]\,m_{\mathcal S}\,d\Omega . \tag{1'}
$$
**The mass density in (1').** Work first at null infinity. The normal term there is a limiting prescription. Use only the primed data to compute it. Write $[A]_F(x)=A(F(x),x)$ and let $D$ *inside* brackets act at fixed $u'$. Denote the tensor news by $\mathscr N'=\partial_{u'}C'$ (distinct from the angular aspect $N_A$). Define
$$
 m_{\mathcal S}=[m']_F+
 \frac14\left(D_A D_B[C'^{AB}]_F-[D_A D_B C'^{AB}]_F\right). \tag{1a}
$$
Thus the correction is
$$
 \frac12 D_A F[D_B\mathscr N'^{AB}]_F+
 \frac14 D_A D_B F[\mathscr N'^{AB}]_F+
 \frac14 D_A F D_B F[\partial_{u'}\mathscr N'^{AB}]_F .
$$
The first term by itself can change a dipole even for a Poincaré translation. In particular, restricting the unmodified primed mass aspect to the graph is insufficient.

To see why (1a) works, change only the retarded-time origin at infinity to $v=u'-F(x)$, keeping the same sphere and restoring Bondi gauge. For a general pullback $u_{\rm old}=u_{\rm new}+s f(x)$ at infinity, put $\mathfrak m=m-\tfrac14 D_A D_B C^{AB}$. The infinitesimal metric transformation [Flanagan and Nichols, Eqs. (2.18a,b)](https://arxiv.org/pdf/1510.03386#page=4) gives
$$
 \delta C_{AB}= f\dot C_{AB}-2(D_A D_B f)^{\rm TF},\qquad
 \delta m=f\dot m+\tfrac14\dot C^{AB}D_A D_B f+\tfrac12 D_A f D_B\dot C^{AB}.
$$
Expanding $D_A D_B(f\dot C^{AB})$ cancels both extra news terms in $\delta\mathfrak m$. Commuting derivatives on the unit sphere gives $2D^A D^B(D_A D_B f)^{\rm TF}=\Delta(\Delta+2)f$. Thus $\partial_s\mathfrak m_s=f\partial_u\mathfrak m_s+\tfrac14\Delta(\Delta+2)f$. Integrating this transport equation and the shear equation to $s=1$ yields
$$
 \mathfrak m_{\rm new}(u,x)=\mathfrak m_{\rm old}(u+f,x)+\tfrac14\Delta(\Delta+2)f,\qquad
 C_{\rm new}(u,x)=C_{\rm old}(u+f,x)-2(D D f)^{\rm TF}.
$$
These agree with [Chen, Wang, Wang and Yau, Theorems 3.1–3.2](https://arxiv.org/pdf/2305.04617#page=9) for the identity angular map. Only the Bondi coordinate transformation is used, without assuming stationary radiation data or a vacuum mass evolution equation.

Take old data primed, $f=F$ and $v=0$. Adding the double divergence of the transformed shear divided by four cancels the pure $F$ term and gives precisely (1a). Hence it is the ordinary Bondi mass aspect in the cut-adapted system on its constant cut. For $Y=1,n_i$, integrating $Y D_A D_B[C'^{AB}]_F$ twice by parts gives zero by trace-freeness. The required moment formula is therefore
$$
 P_{\mathcal S}[Y]=\frac1{4\pi}\int Y\,[m'-\tfrac14 D_A D_B C'^{AB}]_F\,d\Omega.
$$
This formula is independent of which translated chart supplies the data. Indeed under $u=u'+f_a$ one has $\Delta(\Delta+2)f_a=0$, and evaluating $\mathfrak m'$ at $F=u_*-f_a$ cancels the retiming exactly. Its four moments thus reduce to the ordinary constant-cut Bondi moments in the original chart. This comparison proves the equality *after* computing the quantity from primed data. It uses no boost transformation law.

**Radiative check.** Put $x=\cos\theta$, $w=(1-x^2)^2$ and $A=u+u^2/2$. Take smooth axisymmetric shear $C^{xx}=w A$, $C^{\varphi\varphi}=-A$ and $m(0,x)=M$. The area density in these coordinates is one and the double divergence is $\partial_x^2(w A)$ since the two Christoffel terms in the first divergence cancel. Use $u=u'-a x$ and $F=a x$. The transformed shear has $A=A(u'-a x)$. At the graph the raw primed mass differs from $M$ by $2ax(1-x^2)+a^2 w/4$. Its spurious energy and longitudinal momentum are $2a^2/15$ and $4a/15$, respectively. Equation (1a) cancels both pointwise errors in the density. The verifier also tests the Hessian term for a non-affine cut.

**Finite radius.** In (1') the displayed mass integral uses the limiting data. For the single-sphere realization on a Poincaré graph use the finite momentum replacement below. On a general graph (1a) uses primed asymptotic data and their derivatives, without a claim that the arbitrary higher moments can be recovered from one finite sphere.

When $F(x')=u_*$ is constant, $D_A F=0$ so $\tau_i[u_*]=u_* n_i$ and the limiting charge agrees with the limit of (1). Moreover, for any Poincaré cut $F(x')=F_0+\mathbf F\cdot\mathbf n$ (all $\ell\le1$ cuts, including every Poincaré translate of $u=u_*$), the identity $(D^A n_i)(D_A n_j)=\delta_{ij}-n_i n_j$ simplifies the normal multiplier pointwise on $S^2$ to an $\ell\le1$ harmonic:
$$
 \tau_i[F](x') = (F_0+F_j n_j)n_i + F_j(\delta_{ij}-n_i n_j) = F_0\,n_i + F_i . \tag{3}
$$
For every Poincaré graph the limiting normal term is $-F_0p_i-F_i E$. At finite radius use $-F_0p_{r,i}-F_i E_r$ with the Dougan–Mason momentum on the marked spheres and its assumed large-sphere convergence. This agrees with (1) on a constant cut and differs from the limiting normal pairing by $o(1)$, without identifying the finite and asymptotic momenta.

### Direct computation of the spatial-translation shift $-E\mathbf a$

Now change the Bondi origin by a finite Poincaré translation $a^\mu=(a^0,\mathbf a)$ with translation function $f_a(x)=a^0-\mathbf a\cdot\mathbf n(x)$ (satisfying $(D_A D_B f_a)^{\mathrm{TF}}=0$ and $\rho(x')\equiv\mathbf a\cdot\mathbf n'=\tfrac12\Delta_\sigma f_a$). The translated Bondi coordinates $(u',r',x'^A)$ are related to $(u,r,x^A)$ on the outgoing null hypersurface $\mathcal N_{\mathcal S}=\{u=u_*\}$ by
$$
 u' = F(x') + \frac{|D\rho|^2}{2r'} + O(r'^{-2}),\qquad
 r = r' + \rho(x') + O(r'^{-1}),\qquad
 x^A = x'^A + \frac{D^A\rho(x')}{r'} + O(r'^{-2}),
$$
so the same physical cut $\mathcal S$ is the non-constant Poincaré cut $u'=F(x')=u_*-f_a(x')=(u_*-a^0)+\mathbf a\cdot\mathbf n(x')$, i.e. $F_0=u_*-a^0$ and $\mathbf F=+\mathbf a$. We compute both terms of (1') directly:

1. **Exact invariance of $\lim_{r'\to\infty} G'_i(r')$ under any finite Poincaré translation.** Because $\Sigma'_{r'}=\mathcal N_{\mathcal S}\cap\{r'=\text{const}\}$ lies on the exact same null hypersurface $\{u=u_*\}$ as $\mathcal S_r=\{u=u_*,r=\text{const}\}$, the Bondi outgoing null generator $L_0=\partial_r$ remains orthogonal to the tangent vectors $e_A=\partial_A+(\partial_A R)\partial_r$ of $\Sigma'_{r'}$ (where $R=r-r'=\rho+O(r'^{-1})$) and has exact expansion $\theta(L_0)=2/r$ since $\det g_{AB}=r^4\det\sigma$. Imposing $g(\underline L',e_A)=0$ with $g(L_0,\underline L')=-2$ yields $\underline L'=\underline L_0+2g^{BC}(D_C R)\partial_B+(\delta b)\partial_r$. Because $\nabla_{\partial_r}\partial_r=(\partial_r\log U)\partial_r$, $g(\nabla_A\partial_r,\partial_r)=0$, and $g(\nabla_A\partial_r,\partial_B)=\tfrac12\partial_r g_{AB}$ by Koszul's formula, we obtain the exact all-orders identity on $\mathcal N_{\mathcal S}$:
$$
 \zeta_A^{(R)}(L_0)
 = \zeta_A^{(0)}(r) + \frac12(\partial_r g_{AB})g^{BC}(D_C R) - (D_A R)(\partial_r\log U).
$$
Rescaling $L'=\lambda L_0$ by $\lambda=r/r'=1+R/r'$ so that $\theta(L')=2/r'$ subtracts $D_A\log\lambda=(D_A R)/r$, cancelling the $(1/r)D_A R$ piece of $\tfrac12(\partial_r g_{AB})g^{BC}(D_C R)$ identically to all orders:
$$
 \zeta_A^{(R)}(L')
 = \zeta_A^{(0)}(r) + \frac12(\partial_r h_{AB})h^{BC}(D_C R) - (D_A R)(\partial_r\log U).
$$
Expanding to $O(r'^{-2})$ using $\zeta_A^{(0)}(r)=-d_A/(2r)+\zeta_{2,A}/r^2+O(r^{-3})$, $\partial_r h_{AB}=-C_{AB}/r^2+O(r^{-3})$, $\partial_r\log U=O(r^{-3})$, and pulling the one-form back along $x^A=x'^A+(D^A\rho)/r'+O(r'^{-2})$ (which shifts $-d_A/(2r')$ by $-\tfrac1{2r'^2}(\mathcal L_{D\rho}d)_A$ at $O(r'^{-2})$, with all $O(a^2)$ radial and angular corrections pushed to $O(r'^{-3})$) gives
$$
 -r'^2\zeta'_A(x')
 = \frac{r'}{2}d_A(x') - \zeta_{2,A}(x')
 + \frac12\Big[-\rho\,d_A + C_A{}^B D_B\rho + (\mathcal L_{D\rho}d)_A\Big] + O(r'^{-1}).
$$
Since $\rho=\mathbf a\cdot\mathbf n$ satisfies $D_A D_B\rho=-\rho\sigma_{AB}$ and $\Delta\rho=-2\rho$, we have $(\mathcal L_{D\rho}d)_A=(D^B\rho)(D_B d_A)-\rho d_A$. Integrating by parts twice on $S^2$ with $D_A D_B n_i=-n_i\sigma_{AB}$ and trace-free symmetric $C_{AB}$ gives
$$
 \int_{S^2}(D^A n_i)\Big[-2\rho\,d_A + C_A{}^B D_B\rho + (D^B\rho)(D_B d_A)\Big]d\Omega
 = \int_{S^2}\Big[(D^A n_i)C_A{}^B D_B\rho + n_i(D^A\rho)(D^B C_{AB})\Big]d\Omega
$$
$$
 = \int_{S^2}\Big[(D^A n_i)C_A{}^B D_B\rho - C_{AB}\big((D^B n_i)(D^A\rho)-n_i\rho\sigma^{AB}\big)\Big]d\Omega = 0.
$$
Because $(D_A D_B\rho)^{\mathrm{TF}}=0$, the induced shear satisfies $C'^{(r')}_{AB}(x')=C_{AB}(u_*,x')+O(r'^{-1})$, so $\tilde D_A|C'^{(r')}|^2=D_A|C|^2+O(r'^{-1})$. Therefore $\lim_{r'\to\infty}G'_i(r')=\lim_{r\to\infty}G_i(r)$ holds identically for every finite Poincaré translation and arbitrary smooth non-axisymmetric shear.

2. **Normal-component shift.** Substituting $F_0=u_*-a^0$ and $\mathbf F=+\mathbf a$ into (3) and (1') yields
$$
 -\frac1{4\pi}\int_{S^2}\tau_i[F]\,m_{\mathcal S}\,d\Omega
 = -(u_*-a^0)p_i - E a_i = -u_* p_i - E a_i + a^0 p_i .
$$

Combining Steps 1 and 2 directly gives the exact boost translation law on the fixed physical cut $\mathcal S$:
$$
 k'_i[F] = k_i[u_*] - E a_i + a^0 p_i ,
$$
and at finite radius on $\Sigma'_{r'}$ the corresponding completion (2) converges to
$$
 \mathcal K' = \mathcal K - E\mathbf a + a^0\mathbf p,\qquad
 \boldsymbol{\mathcal J}' = \frac{\mathbf W+\mathbf k'\times\mathbf p}{E} = \boldsymbol{\mathcal J} - \mathbf a\times\mathbf p ,
$$
i.e. $\mathcal J'=\mathcal J-a\wedge P$. In particular, for a pure spatial translation ($a^0=0$), $k'_i[F]$ shifts by exactly $-E a_i$ (as independently cross-checked in `verify.py` by the finite-translation Schwarzschild Bondi pullback, where $N'_x=-3Ma$ and $k'_z=-Ma$). Translating the reference of a boosted state produces a transverse orbital rotation $-\mathbf a\times\mathbf p$ even if its spin vanishes. An ordinary rotation of the marked triad rotates all three-vectors in the formulas.

For completeness, if considering data with $P\ne0$ and zero energy component in one frame, pick a Bondi marking with nonzero time component, construct the charge there and transform its six components as a bivector to the requested basis of that same Poincaré algebra. This is a prescription with a specified reference frame, without a claim that arbitrary recalibrations give identical answers. For $P=0$ the raw spinor integral already has an unambiguous finite limit by the vanishing-spatial-momentum case of the cited theorem. Use that limit, for which the translation correction vanishes. In conventional positive-mass applications the main nonzero case is future timelike.

## What has and has not been fixed

The result is a full gravitational angular momentum prescription, with the spin class of Szabados and a boost calibration from the two-surface geometry. It does not assert equality to all six Dray–Streubel components or to a particular Hamiltonian flux prescription. Fixing the spin alone permits the addition of finite, origin-independent orbital terms. Fixing the three boost numbers removes this freedom when $E\ne0$. With only $P$ and $W$ the orbital term cannot be inferred: every element of the three-dimensional kernel leaves both unchanged. Likewise, comparing different radiating cuts would require a flux law and is outside the fixed-cut translation statement.
