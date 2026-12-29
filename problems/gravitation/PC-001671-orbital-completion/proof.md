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

Fix the same physical cut when changing the origin. In the marking above take boosts $Y_i=D n_i$ and rotation fields $R_i(n)=-e_i\times n$, with the displayed sign convention for physical angular momentum. A Lorentz generator with angular part $Y$ has retarded-time part $\tfrac u2 D\cdot Y$. A translation with function $f_a=a^0-\mathbf a\cdot n$ has charge $(4\pi)^{-1}\int m f_a=a^0 E-\mathbf a\cdot\mathbf p$. For $u'=u-f_a$, the new Lorentz generator expressed in the old coordinates differs by the translation
$$
 Y f_a-\tfrac12(D\cdot Y) f_a .
$$
This is a change of generator in the same BMS algebra on the same cut. For the boosts it equals $-a_i+a^0 n_i$, and for rotations $-(\mathbf a\times n)_i$. Hence to evaluate (1) for the displaced boost add its translation charge $-E_r a_i+a^0 p_{r,i}$, using Dougan–Mason for the translations at finite radius. The marked frame and actual integration surface stay fixed. Formula (2) now gives
$$
 \mathcal K_r'=\mathcal K_r-E_r\mathbf a+a^0\mathbf p_r,\qquad
 \boldsymbol{\mathcal J}'_r=\boldsymbol{\mathcal J}_r-\mathbf a\times\mathbf p_r .
$$
This is precisely $\mathcal J'_r=\mathcal J_r-a\wedge P_r$ and agrees independently with the rotation-generator calculation. The same holds in the limit. In particular translating the reference of a boosted state produces a transverse orbital rotation even if its spin vanishes. An ordinary rotation of the marked triad rotates all three-vectors in the formulas.

For completeness, if considering data with $P\ne0$ and zero energy component in one frame, pick a Bondi marking with nonzero time component, construct the charge there and transform its six components as a bivector to the requested basis of that same Poincaré algebra. This is a prescription with a specified reference frame, without a claim that arbitrary recalibrations give identical answers. For $P=0$ the raw spinor integral already has an unambiguous finite limit by the vanishing-spatial-momentum case of the cited theorem. Use that limit, for which the translation correction vanishes. In conventional positive-mass applications the main nonzero case is future timelike.

## What has and has not been fixed

The result is a full gravitational angular momentum prescription, with the spin class of Szabados and a boost calibration from the two-surface geometry. It does not assert equality to all six Dray–Streubel components or to a particular Hamiltonian flux prescription. Fixing the spin alone permits the addition of finite, origin-independent orbital terms. Fixing the three boost numbers removes this freedom when $E\ne0$. With only $P$ and $W$ the orbital term cannot be inferred: every element of the three-dimensional kernel leaves both unchanged. Likewise, comparing different radiating cuts would require a flux law and is outside the fixed-cut translation statement.
