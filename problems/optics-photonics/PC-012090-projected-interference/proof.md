# Depth recovery by projected interference in one multislice scan

**Partial result.** The inverse applies to small, known supports meeting the rank conditions. With a full quadratic span, $R$ supported voxels require at least $R^2+2R$ translated positions. The general extended-object problem remains open.

## Scan budget

Let $m_s$ count sampled translations. The projected real design has at most $m_s-\dim\mathcal Q$ independent rows and needs $2R$ independent columns. In the separated three-aperture construction below, a Hermitian coefficient matrix $H$ whose quadratic scan vanishes has zero Fourier coefficients at each directed difference from $A$ to $B$. These coefficients are entries of $Z_A H Z_B^\dagger$ up to nonzero known factors, with both evaluation matrices invertible. Thus $H=0$, giving $R^2$ independent real nuisance directions. This count assumes the full set of translations resolving those frequencies. The general necessary inequality is $m_s\ge\dim\mathcal Q+2R$.

At five depths a two-by-two support gives $R=20$ and the full-span count is 440. A three-by-three support gives $R=45$ and requires 2115, exceeding 1024. For that larger support the same full-span test has $\alpha=0$ on a 32 by 32 scan. The count alone does not guarantee conditioning, and it is not a lower bound for other inversion methods.

## Scope and geometry

Use the known-support, pure-phase benchmark, in a band-limited **discrete multislice model**. There is a direct solution even at strong phase shifts if the scan has enough vacuum reference information. I give a specimen-independent test on the known scan matrices, prove that passing geometries exist for arbitrarily many distinct slices and give a smaller numerically conditioned example. There is no assertion of uniqueness for arbitrary illumination or for extended stacks without a vacuum margin.

Use a calibrated finite square transverse grid with $N=n^2$ pixels, periodic Fourier propagation, known pixel pitch $d$, unitary DFT $F$ and known wavelength $\lambda$. The Fresnel propagator $P_z$ has Fourier multiplier $\exp(-i\pi\lambda z|\kappa|^2)$ with $\kappa$ in cycles per length. The $m$ slices have distinct known depths $0=z_1<\cdots<z_m=T$. At each depth the diagonal transmission has entries
\[
 T_j(r)=1+t_{jr}=\exp(i\phi_{jr})
\]
on a known pixel set $S_j$ and equals one elsewhere, with a surrounding open vacuum guard region. Let $R=\sum_j |S_j|$. The object may fill the support, with arbitrary phases independently in each slice. The model includes all repeated forward scattering through the specified stack. Vacuum fixes the phase on each slice. Report phase contrasts by principal argument modulo $2\pi$, without unwrapping. The same solution gives absolute phases if they are known a priori to lie in one specified half-open interval of width $2\pi$.

Translate **one** known coherent probe $g$ through grid positions $y$. Denote it by $g_y$ and use one orientation, one energy and a specified set $\mathcal P$ of far-field pixels. Write
\[
 a_p(y)=(FP_Tg_y)_p,\quad Z_{y,jr}=(P_{z_j}g_y)_r,\quad
 H_{p,jr}=(FP_{T-z_j})_{p,r}.
\]
These are known. For each $p$ form the real nuisance subspace $\mathcal Q$ spanned by the real and imaginary parts of the pointwise products $Z_i\overline{Z_k}$ of all column pairs. Its dimension is at most $R^2$. Let $\Pi$ project orthogonally onto its complement in the scan coordinate. Check
\[
 \alpha=\min_{p\in\mathcal P}\sigma_{\min}
 \left(2\Pi [\Re(\bar a_p Z),-\Im(\bar a_p Z)]\right)>0,\qquad
 \beta=\sigma_{\min}(H)>0 .
\]
Here $\bar a_p$ multiplies each row, and full column rank is required. These two small-singular-value tests are sufficient design constraints.

## Exact inverse

Expand the full product of transmissions and propagation steps using $T_j=1+(T_j-1)$. Each nonempty term has a unique first illuminated pixel $i=(j,r)$ at which it uses a deviation $t_i$, and a unique last such pixel $k$. Collect the remaining internal products, including both endpoint factors exactly once, into $D_{ki}$. Explicitly for a chain $i_1=i,\ldots,i_b=k$ of strictly increasing depths its contribution is
\[
 \left(\prod_{\ell=1}^{b}t_{i_\ell}\right)
 \prod_{\ell=1}^{b-1}(P_{z_{i_{\ell+1}}-z_{i_\ell}})_{r_{i_{\ell+1}},r_{i_\ell}} .
\]
The single-vertex chains give $D_{ii}=t_i$ exactly. No longer chain can contribute on the diagonal. Therefore the exact detector amplitude as a vector over translations equals
\[
 A_p=a_p+Z c_p,\qquad C=H D,\qquad c_p=C_{p,:}^{\,T}.
\]
The row transpose here has no complex conjugation. This identity is only for the proof. Enumerating chains is unnecessary.

The observed intensity $I_p$ gives
\[
 \Pi(I_p-|a_p|^2)=2\Pi[\Re(\bar a_p Z),-\Im(\bar a_p Z)]
           \binom{\Re c_p}{\Im c_p},
\]
because $\Pi|Zc_p|^2=0$. **All** orders of multiple scattering remain in the response $c_p$. Only the quadratic intensity nuisance has been removed. Solve these linear systems, assemble $C$, and read off
\[
 T_i=1+(H^+C)_{ii}.
\]
Thus identical intensities are equivalent to equality of all transmissions on this class. Conversely those transmissions determine everything. Per-slice constants cannot vary on the vacuum. A nonzero phase ramp whose exponential is one throughout a two-dimensional open margin is impossible. On the discrete grid a ramp trivial on neighboring vacuum pixels is already trivial on the grid. The unrestricted three-ramp ambiguity therefore produces no distinct pair, and the rank proof excludes all other ambiguities in this class.

## Why a single translated probe can pass the test

The rank conditions are not assumptions about unknown data. Here is a design existence proof. For fixed support locations and depths take the guard grid sufficiently large. Use a sparse coded aperture comprising three disjoint sets of $R$ frequencies each, denoted $A,B,C_0$, with nonzero known amplitudes. Read detector pixels $C_0$. Require all directed differences of distinct aperture frequencies distinct modulo the Fourier lattice, and require invertible evaluation matrices on $A,B$ of the incident atoms
\[
 e^{2\pi i\kappa\cdot r-i\pi\lambda z_j|\kappa|^2}
\]
and on $C_0$ of the outgoing atoms
$e^{-2\pi i\kappa\cdot r-i\pi\lambda(T-z_j)|\kappa|^2}$.
Use physical positions for $r$ here. The atom functions are independent on every open aperture. Restrict to a line with direction separating distinct lateral positions. An identity continues to the complex line. Along the ray with argument $\pi/4$ the terms have distinct lexicographically ordered real growth rates in the quadratic and linear coefficients. Divide by the fastest exponential, pass to infinity and induct. Independence implies the existence of an invertible evaluation matrix by spanning of the evaluation vectors. Nonvanishing determinants form open dense conditions by analyticity. The forbidden difference equalities form finitely many proper subspaces in a sufficiently small alias-free aperture. Approximate a generic choice simultaneously on the reciprocal grid by enlarging the guard. Normalize the probe to unit incident flux.

For detector pixel $p\in C_0$ the known reference is a nonzero single Fourier mode in $y$. Suppose its real interference with $Zc$ belongs to $\mathcal Q$. Write that nuisance as a Hermitian quadratic form on the rows of $Z$. Inspect the scan Fourier coefficients at differences between $A$ and $B$. The interference has none there. By uniqueness of the ordered differences the corresponding nuisance coefficients are precisely entries of that Hermitian form between two invertible bases, including nonzero aperture weights. Thus the entire form vanishes. At the differences between $A$ and $p$, the remaining interference forces all evaluations of $c$ on $A$ to vanish, hence $c=0$. This proves $\alpha>0$. Invertibility on $C_0$ gives $\beta>0$. This is a sufficient geometry, and the direct matrix test also accepts dense probes.

## Stability, depth resolution and cost

If intensity perturbations have Frobenius norm $\eta$, contraction by $\Pi$ and the two inverse bounds imply
\[
 \|\Delta C\|_F\le\eta/\alpha,\qquad
 \|\Delta T\|_2\le\eta/(\alpha\beta)=e .
\]
For $e<1$ the maximum wrapped phase error is at most $\arcsin e$ by the tangent to a disk centered on a unit complex number. In exact data the depth point-spread matrix for the transmission is the identity, even in the presence of other strong layers. A defect on one layer has **zero** off-layer response. With noise one can divide the last phase bound by its known nonzero wrapped contrast to bound off-depth phase contamination. For a difference of two measured stacks, add the two bounds. These claims resolve distinct *grid* depths, with separation as small as the closest specified pair passing the conditioning test. As two depths coalesce at a common lateral position, two columns of $H$ approach equality and $\beta\to0$. No subgrid depth precision is implied.

For $M$ translations and $P$ readout pixels a dense thin factorization of the common nuisance matrix costs $O(MR^4)$ when $M\ge R^2$. Applying that basis and solving the $P$ systems costs $O(PMR^3)$ or less, and the last solve is $O(PR^2)$ for $P\ge R$. All inverses are calibrated once. Store the linear functional on each intensity row (including the projector) to reduce repeated processing to $O(PMR+PR^2)$. The condition is practical for limited known support with abundant translated measurements. Dense calibration for a large unconstrained field of view would be expensive.

## Numerical benchmark

The independent forward path in the verifier uses the full split-step propagation. It never generates data with the response formula. The pitch is 0.1 nm, wavelength 0.0025 nm, the grid is $32\times32$ with all 1024 translations, and a known flat-magnitude phase-coded Fourier probe illuminates a $2\times2$-pixel supported column in five sheets spaced by 24 nm. Their first-to-last distance is 96 nm. Use 256 detector pixels. A two-material interface after the second sheet switches the phase pattern from $(1.9,1.9,-1.6,-1.6)$ to $(-2.1,-2.1,2.4,2.4)$ radians. In the second specimen a buried pixel in sheet three has phase $0.45$ instead of $-2.1$.

The measured design factors are $\alpha=0.008074517$ and $\beta=0.1374459$. Both stacks recover to less than $10^{-9}$ rad maximum phase error without noise. With seeded additive noise of relative Frobenius norm $10^{-4}$, RMS errors are $1.090\times10^{-5}$ and $1.237\times10^{-5}$ rad respectively. At the 24 nm layer spacing the maximum error on other layers in the defect example is $8.68\times10^{-6}$ of its 2.55 rad contrast. This is an illustrative noise realization, with conservative deterministic bounds in the output. These are calibrated discrete simulations. Unknown partial coherence, probe drift, out-of-support scattering, continuous depth variation and the replacement of periodic propagation by a different instrument model require separate treatment.
