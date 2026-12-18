# A stationary clock comparison and a collapse law with the Newtonian limit

**Claim (`partial result` — stationary phenomenological construction):** Three structural qualifications govern what is proved below. First, coordinate independence of the comparison $\mathcal{D}_{ij}$ holds **only relative to an externally specified physical beacon grid** (as shown below, bare isometry classes of unmarked geometries cannot detect a pure translation). Second, instability comes from a **postulated** stochastic collapse law whose $8\pi\ell_P^2$ prefactor and order-one Planck threshold normalization are **inputs chosen** so that the e-fold time approaches $\hbar/E_\Delta$, not consequences derived from spacetime geometry. Third, in relation to prior work, our registered gradient integral is the stationary relativistic form of Penrose's Killing-vector ambiguity integral of squared local acceleration differences (Penrose, *Gen. Rel. Grav.* **28**, 581 (1996); summarized in Diósi, [arXiv:2111.04604](https://arxiv.org/abs/2111.04604), Sec. II), and the stochastic collapse dynamics specializes Diósi's gravity-related collapse model with the unique prefactor $1/2$ fixed by Tilloy and Diósi ([arXiv:2111.04604](https://arxiv.org/abs/2111.04604), Secs. III–IV). The new elements are the explicit beacon-grid pullback formulation with quantitative $L^2$ registration and weak-field error control $(2A\eta+\eta^2)/(8\pi G)$, the bare isometry-class translation obstruction, and the explicit multi-branch completely positive normalized Brownian likelihood-ratio law with Born-weight localization and misclassification tail $\Phi(-\sqrt{2\mathcal{D}_{ij}})$.

## Identification

Consider stationary branches with a timelike Killing field throughout the measurement region, normalized by the same distant reference clock. Use smooth extended sources with finite field energy. In each branch let $N_i=\sqrt{-g_i(\xi_i,\xi_i)}/c$ for the generator of reference seconds, so $N_i\to1$ at infinity. The lapse here is the clock rate along stationary orbits, not a slicing-dependent ADM lapse.

Specify a test grid physically, for instance stationary beacons with material labels and a calibrated reference distance metric $h$ on the label space $B$. Take a continuum idealization with negligible stress, nondegenerate labels and maps $X_i:B\to$ stationary orbits, common at infinity. Equivalently pull back clock data with three prescribed relational position readings on each orbit, with nonsingular calibration. In the Newtonian limit the grid is the same inertial laboratory grid in both branches. It is **not** transported by the displacement of the mass. A rigid frame convention and its metrology are extra physical input. The measured stationary redshift covectors on $B$ are
$$
 b_i=d\log(X_i^*N_i).
$$
They can be obtained by comparing nearby clock rates to the reference by frequency transfer. Equivalently the covariant acceleration of the unit stationary flow is $c^2d\log N_i$ in physical acceleration units, by the Killing equation. No equality of simultaneity slicings is required.

For elapsed reference time $T$ set
$$
 \mathcal D_{ij}=\frac{cT}{8\pi\ell_P^2}
 \int_B |b_i-b_j|_h^2\,dV_h,\qquad \ell_P^2=\hbar G/c^3.
$$
The integral has dimension length. Independent passive coordinate changes of either spacetime change neither pullback, and relabeling the grid transforms $h$ and both forms together. **The comparison is thus coordinate independent only relative to the externally specified physical beacon grid $B$ (and its reference metric $h$)**. It is sensitive to the registration, as it must be. If only the two unmarked metrics up to independent diffeomorphisms are provided, identical isolated bodies translated relative to a putative origin have isometric stationary geometries. Any comparison on those equivalence classes vanishing on equal inputs must vanish on that pair. Yet two distinct translated smooth compact mass profiles have strictly positive Newtonian difference energy. A common frame or equivalent external identification cannot simply be dropped. Notice also that in physical acceleration units $c^2 d\log N_i$, $\int_B |c^2 b_i - c^2 b_j|_h^2\, dV_h$ is the stationary relativistic counterpart of Penrose's Killing-vector ambiguity measure of squared acceleration differences (*Gen. Rel. Grav.* **28**, 581 (1996); see Diósi, [arXiv:2111.04604](https://arxiv.org/abs/2111.04604), Sec. II).

## Weak-field matching

Take $h$ Euclidean in the reference calibration and assume the pulled-back log clock rates have $c^2 b_i\to d\phi_i$ in $L^2$, where $\Delta\phi_i=4\pi G\rho_i$ with decay at infinity. This is the Newtonian redshift limit with finite-energy convergence. More generally one can use uniformly converging, uniformly equivalent grid metrics. Writing $f=\rho_i-\rho_j$,
$$
 \lim \frac{\hbar\mathcal D_{ij}}{T}
 =\frac1{8\pi G}\int|\nabla(\phi_i-\phi_j)|^2
 =\frac G2\iint\frac{f(x)f(y)}{|x-y|}\,dx\,dy=:E_\Delta.
$$
Integration by parts and the decaying Newtonian Green function give the second equality. Smooth compact sources suffice. If the error in the differential difference in acceleration units is at most $\eta$ in $L^2$ and the Newtonian difference has norm $A$, the error in this energy is at most $(2A\eta+\eta^2)/(8\pi G)$. This controls registration errors as well as weak-field corrections. Point masses would require smearing. The numerical normalization selects the half-self-energy convention.

## A consistent stability postulate

For finitely many orthogonal stationary branches use vectors
$$
 u_i=\sqrt{c/(4\pi\ell_P^2)}\, b_i
$$
in the real Hilbert space of grid covectors (subtract a common reference if necessary). Only their finite-dimensional span is needed. Let $Y_T$ have under a reference measure standard Brownian increments on that span. With normalized initial amplitudes $\alpha_i$, form unnormalized amplitudes
$$
 z_i(T)=\alpha_i\exp(u_i\cdot Y_T-\|u_i\|^2T)
$$
in the interaction picture. Postulate the physical trajectory law by weighting reference histories through time $T$ by $\sum_i|z_i(T)|^2$, using the normalized vector on that trajectory. This weight is a mean-one martingale by the Gaussian moment formula. Thus the prescription is consistent in time. It gives a trajectory model beyond ordinary unitary dynamics. Stationary branch phases can be restored separately.

The ensemble matrix element equals $\mathbb E_{\rm ref} z_i z_j^*=\alpha_i\alpha_j^*\exp(-\|u_i-u_j\|^2T/2)$, hence the exponent is exactly $\mathcal D_{ij}$. This law is completely positive even on many branches since the multiplier is a Gram matrix of normalized likelihood amplitudes. Under the physical law the observed path has the mixture distribution of Brownian motions with drifts $2u_i$ and weights $|\alpha_i|^2$ by completing the Gaussian square. Conditioned on drift $2u_i$, the log ratio of posterior probabilities of $i$ to $j$ has mean increment $4\mathcal D_{ij}$ and variance $8\mathcal D_{ij}$. Distinct drift classes separate almost surely by the Brownian strong law, with the Born weights. For two equally weighted branches the optimal misclassification probability at time $T$ is the standard normal lower tail at $-\sqrt{2\mathcal D_{ij}}$. Thus the order-one threshold controls both the loss of ensemble contrast and single-run localization, without equating an ensemble decay to a particular first-passage time.

The e-fold time is $T_*=8\pi\ell_P^2/(c\|b_i-b_j\|^2)$, tending to $\hbar/E_\Delta$ for nonzero Newtonian difference. This construction specifies a stationary phenomenological law rather than a consequence derived from geometry: both the order-one Planck threshold and the $8\pi\ell_P^2$ prefactor (matching the unique $1/2$ prefactor in the Diósi–Tilloy stochastic collapse model, [arXiv:2111.04604](https://arxiv.org/abs/2111.04604), Secs. III–IV, so that $T_* \to \hbar/E_\Delta$) are **postulated inputs**. General relativity by itself neither selects the comparison metric nor imposes this noise, as witnessed by ordinary unitary evolution of the same branch labels. No generally covariant dynamical field theory of the noise, universal stress-energy conservation or collapse of geometries with identical clock gradients is asserted.
