# Lateral-size bound for separated absorbing patterns under bare-background illumination, excluding substrate contact lines

The uniform local interface estimates require a patch size that survives at every boundary point. A substrate contact line creates three media in arbitrarily small patches. The background Green estimate also needs a prescribed incident solution with the patch bound. Neither a waveguide input normalization nor moving a touching pattern infinitesimally off the substrate supplies these two uniform hypotheses.

I give a Maxwell upper bound uniform in the side length at fixed thickness under geometrical regularity and background assumptions. It covers arbitrarily weak **positive** pump and harmonic absorption. It leaves the exact lossless limit and the sharp thickness dependence open.

## Class and estimate

Scale lengths by a fixed reference length and normalize input power to one. Use peak phasors, nonmagnetic scalar linear permittivities, and an undepleted pump. The background is a planar interface between transparent positive media with distinct indices at the pump. The design contrast, of modulus at most $X$, is confined above it in $0<z<h$ and supported on the absorbing patterned material $D$. Let $\operatorname{Im}\epsilon_r\ge d_1,d_2>0$ there at $\omega,2\omega$ respectively. All other channels are passive. Write $P_{NL}=\epsilon_0\chi:E_1 E_1$ with any phasor factor included in $\chi$.

Assume a fixed source-free neighborhood of the material and a uniform smooth-interface feature condition at radius $a$: after scaling by $a$, local charts are single $C^{2,1}$ graphs with uniform bounds or homogeneous patches, with uniformly positive real parts and bounded piecewise constant permittivities. A flat interface with continuous full film coverage is allowed, as are rounded structures away from the interface. Triple lines, sharp sidewall feet or vanishing clearances are not covered. The prescribed incident/background field has $L^2$ norm bounded by $I_a$ on each enlarged patch (radius up to $4a$). Port delivery must admit this background representation. No additional laterally guided pole in the background is allowed. A lossless semi-infinite patterned access guide with unknown, design-dependent feedback is not automatically included.

With $D_1^2=2/(\omega\epsilon_0 d_1)$, the result in compatible units is
$$
{P_{\rm out}\over P_{\rm in}^2}
\le {\omega\epsilon_0\|\chi\|_\infty^2\over4d_2}
 D_1^2 C_a^2
 [I_a+C_b(1+h+8a)^2XD_1]^2 .
$$
Here the normalization and the physical field norms must use the same volume units. $C_b$ depends on the two background media and frequency. $C_a$ is a local estimate of order $a^{-3/2}$ times a function of the scaled frequency and fixed chart and material bounds. Neither depends on the number of cells or their lateral spread. At fixed chart scale this gives at most quartic growth with thickness and **constant order in lateral size**. If enlargement allows padding with empty space and some fixed design gives positive conversion, the lateral order is sharp and the nondecreasing supremum has a finite nonzero limit.

## 1. Absorption and power balance

Passivity gives $\|E_1\|_{L^2(D)}\le D_1$. With no harmonic incident field the sum of all escaping harmonic powers is bounded by
$$
\omega\int_D(|P_{NL}|\,|E_2|-\epsilon_0 d_2|E_2|^2)
\le {\omega\over4\epsilon_0d_2}\|P_{NL}\|_2^2 .
$$
This is the harmonic Poynting identity and pointwise completion of a square. It already includes unwanted channels. It remains to bound the pump maximum uniformly, which does not follow from the absorption integral alone.

## 2. Why the slab resolvent stays bounded

Let $G$ map volume contrast times field in the upper layer to the scattered electric field of the planar background. Then
$$
\|G f\|_{L^2(\mathbb R^2\times[-4a,h+4a])}
\le C_b(1+h+8a)^2\|f\|_{L^2(\mathbb R^2\times[0,h])}.
$$
Here is a horizontal Fourier proof. Write $\rho=|k_\parallel|$, $\beta_j=\sqrt{k_j^2-\rho^2}$ on the outgoing branch with $j=1$ above, 2 below. The plane-wave Green dyadic follows by solving the vertical Helmholtz ODE with continuity of tangential fields. Besides the bounded longitudinal contact term, its upper-space contributions have a common factor proportional to $1/\beta_1$. For source depth $z'$ they are a direct term with phase $e^{i\beta_1|z-z'|}$ and a reflected term with phase $e^{i\beta_1(z+z')}$. For TE the dyads coincide. For TM use polarization vectors $(\mp\beta_1\hat k_\parallel+\rho\hat z)/k_1$ for up/down waves. The direct dyad is same-direction on both indices, and the reflected dyad is up/down. Thus at $\beta_1=0$ they coincide to $O(|\beta_1|)$. The reflected coefficients are
$$
r_s={\beta_1-\beta_2\over\beta_1+\beta_2},\qquad
r_p={\epsilon_2\beta_1-\epsilon_1\beta_2\over\epsilon_2\beta_1+\epsilon_1\beta_2}.
$$
Both tend to $-1$ there, with linear remainder. The transmitted coefficients have a factor $\beta_1$ in the numerator and bounded polarizations at finite $\rho$. There are no real zeros of the denominators since the light lines are distinct and both permittivities positive.

**Thickness accounting.** The difference of the two phases divided by $\beta_1$ is bounded by $2\min(z,z')$, not by a thickness-independent constant. Consequently the vertical Schur estimate for this low-frequency part costs $C_b(1+h+8a)^2$. Near $\beta_2=0$ no singularity remains. On compact transverse-frequency intervals the transmitted part is uniformly bounded. At large $\rho$, a bound on the noncontact dyad is $C\rho e^{-c\rho |z-z'|}$ for the direct term and $C\rho e^{-c\rho(|z|+z')}$ for reflection and transmission. This follows from the at-most-quadratic polarization products and the inverse vertical wave number. Both have uniformly bounded vertical Schur norms. Plancherel now proves the slab estimate with the squared thickness factor. The grazing cancellation is essential for uniformity in $L$ even with this conservative thickness estimate.

## 3. From a layer estimate to a material maximum

In a source-free chart the local transmission estimate is
$$
\|E\|_{L^\infty(B_a\cap D)}\le C_a\|E\|_{L^2(B_{4a})}.
$$
For clarity, cut off on nested balls. Testing curl-curl Maxwell against a cutoff squared times the field bounds the interior $L^2$ curl by the larger $L^2$ norm (absorb the cutoff cross term). Take the whole-space Helmholtz decomposition of a smoothly cut-off field $w+\nabla u$, $\operatorname{div}w=0$. Its solenoidal part is $H^1$ by the curl bound and the Fourier projection identity. In a smaller ball $-\Delta w=k_0^2\epsilon_r E$ distributionally, so interior Poisson regularity gives $H^2$. Now $\operatorname{div}(\epsilon_r\nabla u)=-\operatorname{div}(\epsilon_r w)$. Flatten the interface. Two successive tangential difference quotients of this weak equation, tested with the corresponding localized quotient of $u$, control up to two tangential derivatives of $\nabla u$ in $L^2$. The real part gives coercivity, the transformed coefficients have bounded tangential derivatives through order two, and $\epsilon_r w$ is piecewise $H^2$. No transverse jump is differentiated in this step. In each half chart solve the strong equation for the second normal derivative (the normal coefficient is bounded away from zero), then differentiate tangentially once and normally once to recover the mixed and third normal derivatives. This gives piecewise $H^2$ control of $E$ on the inner chart. Extension on each smooth half and $H^2\hookrightarrow L^\infty$ complete the local estimate. Scaling gives the stated factor. See also [Maxwell interface regularity](https://link.springer.com/article/10.1007/s00033-023-02021-w).

Apply this locally to $E_1=E_{\rm inc}+G[(\epsilon_r-\epsilon_{bg})E_1]$, using the layer estimate only on the scattered part. Then $\|E_1\|_{L^4(D)}^4\le \|E_1\|_\infty^2 D_1^2$. This completes the proof.

## 4. Leakage and the singular limit

For comparison in an isolated, doubly resonant coupled-mode approximation let the energy-normalized pump obey $0=-(e_1+b_1)a_1+\sqrt{2e_1}s$ and $0=-(e_2+b_2)a_2+\beta a_1^2$, where $b_j$ are intrinsic absorption plus unwanted radiation half widths and $e_j$ useful coupling half widths. Then the coefficient is
$$
|\beta|^2\left({2e_1\over(e_1+b_1)^2}\right)^2
{2e_2\over(e_2+b_2)^2}
\le {|\beta|^2\over8 b_1^2 b_2}.
$$
Equality requires both ports critically coupled. This identifies the role of out-of-plane losses. The Maxwell bound ceases to give a finite uniform estimate as $d_j\to0$. The modal expression alone is not a construction of designs maintaining overlap and simultaneous critical coupling in that limit. The true lossless optimum remains open. See [the original SHG limits](https://arxiv.org/abs/2307.06414).
