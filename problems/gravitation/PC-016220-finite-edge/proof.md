# Finite-edge holonomies in the Lorentzian scalar and tensor constraints

## Result

First-class closure is possible. A finite-edge insertion in the quadratic Hamiltonian works with an explicit matter-dependent counterterm, leaves the bracket deformation $\Omega$ of the seed unchanged, and changes **both** physical mode transfer matrices. The change cannot be absorbed into background coefficients multiplying the usual finite list of local monomials. There is also a precise qualification to “cannot be absorbed”. If arbitrary new finite-range counterterms are allowed, closure alone does not fix even the existence of a power-spectrum shift. A second admissible completion can remove it. The problem does not specify a particular full-connection regulator or a finite ansatz for the new spatial terms.

We give the regulator, the off-shell bracket check and a spectrum test. We work at the order of linear cosmological perturbation theory. All statements of closure refer to that order. In particular no nonlinear generally covariant completion to all perturbative orders is assumed.

## 1. Starting constraints and counting

Use real Lorentzian variables with $\kappa=8\pi G$, $\gamma\ne0$, $p=a^2$, $\bar K_i{}^a=c\,\delta_i{}^a$, $A=\Gamma(E)+\gamma K$ and $\{K,E\}=\kappa$ times the component identity and spatial delta. Remove the zero mode of perturbations, e.g. on a large flat three-torus. Use a canonical minimally coupled scalar with potential $V$ and homogeneous momentum $\pi$. In conformal time set
\[
 v=\pi/p,\qquad g=\frac{\sin(\bar\mu\gamma c)}{\bar\mu\gamma},\qquad
 \mathcal H=\frac{\sin(2\bar\mu\gamma c)}{2\bar\mu\gamma},\qquad
 \Omega=\cos(2\bar\mu\gamma c),\qquad \bar\mu\propto p^{-1/2}.
\]
Here $v=\bar\phi'$ and $\mathcal H=a'/a$ on the background. In these conventions $c$ is the homogeneous extrinsic curvature and the homogeneous connection is $\gamma c$.

For definiteness use the standard closed deformed-algebra Hamiltonian of Cailleteau et al., [1111.3535](https://arxiv.org/abs/1111.3535), Eqs. (9), (24)–(29), (51)–(60), with the vector and tensor gradient contractions of [1206.6736](https://arxiv.org/abs/1206.6736), Eqs. (16)–(20). In their notation $\bar k=c,\ \mathbb K[1]=g,\ \mathbb K[2]=\mathcal H$. To specify the seed explicitly, the two corrected linear and mixed coefficients are $\mathbb K[s_1]+\alpha_1=\mathcal H$ and $\mathbb K[s_2]+\alpha_6=2\mathcal H-c\Omega$. The others are
\[
 \alpha_2=2g^2-2c\mathcal H,\qquad
 \alpha_3=\alpha_9=0,\quad
 \alpha_4=\alpha_5=\alpha_{10}=\Omega-1,\quad
 \alpha_7=\alpha_8=-4g^2+6c\mathcal H-2c^2\Omega .
\]
Use the usual spatial diffeomorphism and Gauss constraints. Equivalently use the seed on symmetric triad variables after linear internal rotations have been separated, with the three rotation momenta as Gauss constraints. A Gauss-invariant extension is obtained by evaluating the symmetric representative of each linear rotation orbit. For instance the antisymmetric part of the triad fixes the infinitesimal aligning rotation uniquely since $p>0$. This is the standard linear reduction modulo the Gauss constraint. Terms proportional to Gauss only change the representative of the algebra. The construction below also works with the classical Lorentzian seed $g=\mathcal H=c,\ \Omega=1$ while keeping a finite regulator length in the perturbations.

Count $\delta N,N^i$ and internal rotation multipliers as first order, with homogeneous lapse $\bar N$ of order zero. Keep
\[
 H[N]=\bar N(C_0+C_2)+H_1[\delta N],\qquad
 D=D_1[N^i],\qquad G=G_1[\theta].
\]
Brackets include background brackets and perturbation brackets. The seed closes through total order two, with the $H,H$ bracket given modulo Gauss by
\[
 D_1\!\left[\frac{\Omega}{p}
       (\bar N_1\partial^i\delta N_2-\bar N_2\partial^i\delta N_1)\right].
\]
We will modify $C_2$ alone. A useful sufficient condition is that the addition commute with $H_1,D_1,G_1$ in the perturbation bracket with background parameters fixed. Indeed brackets with the homogeneous Hamiltonian cancel by antisymmetry of the two homogeneous smearings. Background derivatives against an inhomogeneously smeared generator give higher total order. In $\{H,D\}$ the right side involves a lapse of order two, so inserting the new $C_2$ there makes no difference at this order. Thus the sufficient condition preserves the complete seed algebra. This reasoning would not suffice for arbitrary zeroth-order inhomogeneous lapses together with a truncation omitting cubic terms.

## 2. A holonomy of the perturbed connection

For a unit direction $n$ use a straight edge centered at $x$ of coordinate length $L$. With $\tau_i=-i\sigma_i/2$ and $\tau_n=n^i\tau_i$, let $U_L$ be the path-ordered exponential of $A_n$ with later parameters on the left. Define
\[
 Y_L=e^{-\gamma c L\tau_n/2}U_L e^{-\gamma c L\tau_n/2},
 \qquad r_L(n,x)=-\frac{2}{L}\operatorname{tr}(\tau_n Y_L).
\]
These quantities use the background triad to identify internal and spatial directions. Individual open-edge components are not required to be gauge invariant. We check the constraints on the final insertion. One can also align the endpoint frames by the triad before taking the components.

Write $A=\bar A+A_1+A_2+\cdots$ where $A_1=\delta\Gamma+\gamma\delta K$ and $A_2$ includes the quadratic Taylor term of the spin connection. Set
\[
 X_j(s)=\operatorname{Ad}_{\exp(-s\gamma c\tau_n)}
               (n^i A_{j,i}(x+sn)).
\]
Variation of the transport equation gives, with $|s|,|t|\le L/2$,
\[
 Y_L=1+\int X_1(s)ds+\int X_2(s)ds+
             \int_{s>t}X_1(s)X_1(t)\,ds\,dt+O(3).
\]
The insertion below is quadratic in differences of $r_L$ with **zero** homogeneous value. The two second-order terms would first contribute at order three, hence neither can be used to change the quadratic result. The trace rotates about its own axis. Consequently, exactly in $\gamma c L$ and in spatial gradients,
\[
 r_L^{(1)}(n,k)
 =\operatorname{sinc}\!\left(L\,\mathbf k\cdot n/2\right)
             n^i n^a A_{1,ia}(\mathbf k).
\]
This includes every spatial Taylor coefficient of the linear perturbation. Here $\operatorname{sinc}x=\sin x/x$ with its continuous value at zero.

For each nonzero wavevector write $k=|\mathbf k|$, $u=\mathbf k/k$, $P=1-uu^t$. Use $n=u$ and the cone $n=(u+m)/\sqrt2$ with $m$ ranging over unit vectors transverse to $u$. Take lengths $\ell,\sqrt2\ell$ respectively, where for example $\ell=\ell_{\rm phys}/a$. Use the *same two sets of edges* at half these lengths. The cone prescription can be applied to the Fourier coefficients of the family of all straight-edge holonomies. It is rotationally covariant. With the average over the transverse circle form
\[
 S_\ell=\frac{2\langle r_{\sqrt2\ell}\rangle-r_\ell(u)}{\gamma},
 \qquad T_\ell=8\langle(mm^t-P/2)\,r_{\sqrt2\ell}\rangle .
\]
To first order
\[
 S_\ell=s_\ell K_\perp,\quad T_\ell=s_\ell A_{\rm TT},
 \quad s_\ell=\operatorname{sinc}(k\ell/2),\quad
 K_\perp=\tfrac12 P^{ia}\delta K_{ia},\quad
 A_{\rm TT}=\left[P A_{1,\mathrm{sym}} P\right]^{\mathrm{TF}_P}.
\]
These identities follow from the second and fourth moments of the transverse unit circle, $\langle m_i m_j\rangle=P_{ij}/2$ and $\langle m_i m_j m_k m_l\rangle=(P_{ij}P_{kl}+P_{ik}P_{jl}+P_{il}P_{jk})/8$. The symmetric transverse trace of $\delta\Gamma$ vanishes. In the aligned frame the linear spin connection is a curl on one index of the symmetric coframe perturbation, so both its total trace and its double longitudinal contraction vanish. A change of linear internal gauge adds a gradient to the connection and a skew rotation of the background, neither of which contributes here.

## 3. Insertion, counterterm and closure

Define $f_\ell=s_\ell-s_{\ell/2}$ and $F_\ell=f_\ell^2$. Use real modes or sum the usual reality-related Fourier pairs with the common factor $1/2$. Choose real smooth background coefficients $d_s,d_t$, with units making each term a conformal Hamiltonian. They can be nonnegative and of compact support in a background epoch. Insert into $H[N]$ the quadratic part of
\[
 \frac{\bar N}{2a}\sum_{\mathbf k\ne0}
 \left\{ d_s v^2|S_\ell-S_{\ell/2}|^2
             +d_t\|T_\ell-T_{\ell/2}\|^2\right\}.                 \tag{1}
\]
This choice measures the squared difference of two holonomy approximants of the same connection components. It vanishes on a homogeneous geometry and in the small-edge limit. It is one higher-spatial-derivative regularization of the perturbative sector, with the ordinary homogeneous holonomy correction kept in the seed.

There is a scalar anomaly in (1). To find it, use a lapse perturbation $a\xi$. At fixed background the density of the gravitational linear generator times $2\kappa$ is
\[
 -4a\mathcal H\,{\rm tr}\delta K
 -a^{-1}(3g^2-2c\mathcal H){\rm tr}\delta E
 +2a^{-1}\partial_i\partial_j\delta E^{ij}.
\]
The matter density contains $(\pi/a^3)\delta\pi+a^3 V_{,\phi}\delta\phi+
 (-\pi^2/(4a^5)+a V/2){\rm tr}\delta E$. Hence
\[
 \delta_\xi K_\perp=b\xi,\qquad \delta_\xi\delta\phi=v\xi,
 \quad b=\frac{-3g^2+2c\mathcal H+\kappa(-v^2/2+pV)}2 .
\]
The double gradient disappears under $P$. The TT part of $\delta K$ has zero variation. The variation of the triad is pure trace, whose spin connection has zero TT component. Thus $\delta_\xi A_{\rm TT}=0$. Under $D_1$ the variation of $\delta K$ from the homogeneous field is longitudinal on a spatial index, the scalar has zero variation and the flat background spin connection varies at most by an internal gauge derivative. Under $G_1$ the projected connection components are unchanged by the gradient and skew terms just noted. These statements also follow before solving any perturbative constraints.

Add the following counterterm, with the same measure and lapse factor as (1):
\[
 \boxed{\quad
 \frac{\bar N}{2a}\sum_{\mathbf k\ne0}d_s F_\ell
  \left[-2v b\,\operatorname{Re}(K_\perp^*\delta\phi)+b^2|\delta\phi|^2\right] .
 \quad}                                                        \tag{2}
\]
Then the net addition in conformal time is
\[
 \Delta H_2=\frac12\sum_{\mathbf k\ne0} F_\ell
      \left[d_s |v K_\perp-b\delta\phi|^2+d_t\|A_{\rm TT}\|^2\right].       \tag{3}
\]
The scalar combination has zero variation **off** the background constraint surface. No inverse scalar velocity appears. This proves the sufficient bracket condition of §1. Neither diffeomorphism nor Gauss constraints need correction, and the structure factor remains $\Omega$. One can also use the same calculation with classical seed and deformation factor one.

The correction is a functional of the perturbed phase space, including matter. In particular (2) is outside the usual background-only gravitational coefficients multiplying the old local monomials. To see why those coefficients alone cannot complete the raw scalar choice, vary the first term in (1). The anomaly at fixed background contains $d_s v^2 b F_\ell K_\perp\,\xi$. For generic $vb\ne0$ this dependence on $k$ cannot be cancelled by a finite polynomial in spatial derivatives with background-dependent coefficients. On a fixed ray the projectors are constant while $F_\ell$ is nonpolynomial, bounded, decays at infinity and is not identically zero. The tensor addition already closes without (2). Its dependence on $k$ also cannot be cancelled by such local coefficients.

The gradient content is explicit:
\[
 F_\ell=(k\ell)^4/1024+O((k\ell)^6).
\]
In the **quadratic form** the denominators from $P$ have degree at most four in $k$ since the TT projection is orthogonal and idempotent. Thus there is no residual inverse-power singularity in the kernel. In fact $F_\ell/k^4$ is entire in $\mathbf k$ with finite exponential type. To see finite spatial range directly, $\operatorname{sinc}(kr)$ is the Fourier transform of normalized sphere measure of radius $r$ in three dimensions. The inverse Laplacian of the difference of two such measures has compact support by the spherical shell theorem, since their masses are equal. Squaring its multiplier convolves two compact kernels. Polynomial derivatives do not enlarge the support. This makes (3) a finite-range insertion even though the separate polarizations used to derive it are Fourier projections. It has no additional time derivatives.

## 4. Physical equations

Use the usual gauge-invariant curvature $\mathcal R$ with the sign that the conformal spatial perturbation is $+\mathcal R$ on a comoving slice. Put
\[
 r=\frac{u_i u_j\delta E^{ij}}{2p},\qquad
 v\mathcal R=v r-\mathcal H\delta\phi.
\]
The spatial derivative part of the scalar triad deformation drops out of this longitudinal contraction of the densitized triad. With $D_g$ as in Eq. (10) of 1111.3535, the scalar projection of the linear momentum constraint is
\[
 2p(K_\perp-c r)+\kappa\pi\delta\phi=0 .
\]
The homogeneous constraint is $-3g^2+\kappa(v^2/2+pV)=0$, so $b=c\mathcal H-\kappa v^2/2$. It follows on the constrained subspace that
\[
 v K_\perp-b\delta\phi=c v\mathcal R .
\]
In particular (2) vanishes on the comoving gauge slice and does not undo the full-connection signal there. On intervals with nonsingular curvature variable, $z_s=a v/\mathcal H$ and the usual seed action has kinetic coefficient $z_s^2$. Equation (3) gives
\[
 (z_s^2\mathcal R_k')'
       +\big(z_s^2\Omega k^2+d_s F_\ell c^2v^2\big)\mathcal R_k=0.       \tag{4}
\]
Here and below the unchanged linear constraints and symplectic structure allow the additional gauge-invariant quadratic functional simply to be restricted to the reduced space. Background-dependent canonical transformations add the same time derivative to both Hamiltonians.

For the tensor use unit-norm polarization tensors, $\delta E_{\rm TT}=-p h/2$. Let $M=p/(4\kappa)$ and use the canonical tensor momentum
\[
 \Pi=M(2\delta K_{\rm TT}-c h).
\]
Indeed $\{h,\delta K_{\rm TT}\}=2\kappa/p$ per polarization and the seed equation for $\delta E_{\rm TT}$ gives $h'=\Omega(2\delta K_{\rm TT}-c h)$, using $p'=2\mathcal H p$ and mixed coefficient $2\mathcal H-c\Omega$. The usual tensor equation, Eq. (31) of 1206.6736, then gives $\Pi'=-M k^2 h$. One may use this first-order pair through $\Omega=0$ without division by $\Omega$.

The linear spin connection is half the spatial curl of $h$ on a transverse index, as follows from the torsion-free triad equation. Label circular polarizations by its eigenvalue $\sigma k/2$ with $\sigma=\pm1$, specifying the orientation convention. Thus the full tensor connection on a mode is
\[
 A_\sigma=\frac{\gamma c+\sigma k}{2}h_\sigma
               +\frac{\gamma}{2M}\Pi_\sigma
            =w_\sigma^t X_\sigma,\qquad X_\sigma=(h_\sigma,\Pi_\sigma)^t .
\]
The tensor equations for the corrected theory are
\[
 X_\sigma'=J
 \left[\begin{pmatrix}M k^2&0\\0&\Omega/M\end{pmatrix}
          +d_t F_\ell\, w_\sigma w_\sigma^t\right] X_\sigma,
 \qquad J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.                     \tag{5}
\]
The relation between $h'$ and $\Pi$ used in deriving the seed applies before the addition. The canonical definition of $\Pi$ remains fixed afterward. The choice using a single real connection need not preserve parity. Pairing with the time-reversed connection and averaging the two squared norms removes the odd cross term if parity is desired.

Use the original canonical perturbations where a scalar clock or curvature chart degenerates. Equations (1)–(3) themselves are regular for $p>0$. Closure at this order does not resolve any signature-change or initial-state problem already present in an $\Omega<0$ prescription.

## 5. Spectrum test and the freedom left by the constraints

Specify a background, a state and a common evolution prescription. For each mode take the real canonical covariance $C_{\rm in}(k)$, using $\Pi_s=z_s^2\mathcal R'$ for (4). If $U_k$ is the fundamental matrix of the corresponding equation, the dimensionless power in the unit polarization convention is
\[
 \mathcal P(k)=\frac{k^3}{2\pi^2}
     [U_k C_{\rm in}(k) U_k^t]_{11}.
\]
Sum over $\sigma$ for total tensor power. This gives the spectrum for an arbitrary smooth coefficient choice without modifying the canonical commutator. The matrices are symplectic. A state-independent numerical spectrum is not determined by a closure problem.

Here is an existence test for genuinely different primordial powers, with **the same** homogeneous evolution and incoming state. Take a regular monotone interval in an expanding single-field solution, with $vc\ne0$ and $\Omega>0$. Choose $d_s$ or $d_t$ a smooth background bump localized near $\eta_*$, with conformal-time integral $\varepsilon$. Such functions can be prescribed using the monotone value of $p$ on that interval. Use $k$ with $F_\ell(k,\eta_*)\ne0$. In the narrow-bump limit the extra evolution is
\[
 K=1+\varepsilon F_\ell J w w^t ,
 \qquad w=(cv,0)^t\quad\text{or}\quad w=w_\sigma
\]
evaluated at the bump. Indeed rescaling the integration interval freezes the smooth coefficients, the seed term has vanishing integral there and $(Jww^t)^2=0$. The fundamental matrices converge by the integral equation for this linear system. Let $C_*$ be the positive definite incoming covariance at the bump and let $r_f$ be the first row of the remaining seed transfer to the desired late observation time. The variance there is
\[
 r_f C_* r_f^t+
 2\varepsilon F_\ell (r_f Jw)\,w^t C_* r_f^t+
 \varepsilon^2 F_\ell^2(r_f Jw)^2\, w^t C_* w.
\]
For the scalar the quadratic term is strictly positive whenever the momentum-to-curvature entry is nonzero. For example a short time before observation that entry is the time separation divided by $z_s^2$ to leading order. For either tensor it is positive near observation since $r_f Jw\to\gamma/(2M)$. One may choose an interval with superhorizon modes and a finite late primordial readout, or propagate to a prescribed later time with the formula above. For an open set of nonzero bump strengths the variance is different, and by continuity this holds for smooth finite-width choices. The test establishes an effect without assuming a universal vacuum through a region of changed signature.

Finally, the permitted counterterm class matters. With (2) and a fixed choice (1), both (4) and (5) retain the edge length through $F_\ell$. No redefinition of the old background functions multiplying finitely many spatial derivatives reproduces these equations for all $k$. But **if** the allowed counterterms include arbitrary finite-range functionals, any multiple of (3) is itself a homogeneous solution of the anomaly equations. In particular subtracting (3) restores the seed while preserving closure and the small-edge limit. This proves two separate conclusions: absorption by closure is not forced, and a nonzero signal immune to every unconstrained counterterm choice cannot be inferred. Predictions require a regulator and a physical matching condition for the gauge-invariant coefficients.

This solution is at effective perturbative order, with a specified finite-range regulator of open-edge holonomies in background frames. It is not a derivation of the coefficients from full quantum gravity. The counterterm (2) involves perturbations and their spatial kernels beyond the local background-only and restricted full-variable substitutions studied in the earlier literature.
