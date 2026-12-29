# Flat electrostatic initial-data copy and nondegenerate chiral curvature-square rewriting

**Claim status:** Partial result for PC-6242 (not a full solution of the general classical double-copy problem).

## Headline results and explicit limits

This note presents two limited classical gauge–gravity constructions together with an explicit accounting of their boundaries and prior work:

1. **Flat electrostatic initial-data correspondence (Sections 1–2):** On a marked Cauchy slice $\Sigma_0 \cong U \subset \mathbb R^3$, positive harmonic electrostatic potentials $\Phi$ for flat Maxwell fields $A = 4(\Phi - 1)\,dt$ correspond bijectively to time-symmetric ($K_{ij}=0$), conformally flat ($h_{ij}=\Phi^4\delta_{ij}$) vacuum Einstein initial data and hence (via the vacuum Cauchy development theorem) to their maximal globally hyperbolic developments. For finite point-charge (Brill–Lindquist) superpositions $\Phi = 1 + \sum_\alpha c_\alpha / |x - a_\alpha|$, the initial electric Weyl tensor takes the explicit quadratic form (1) in the flat Coulomb field strengths $v_{\alpha i} = F^\alpha_{it}/4$ and harmonic potentials. This recovers Schwarzschild for one centre and yields an explicit three-centre Petrov type I example with no local spacetime Killing field near the test point (hence no single flat-background vacuum Kerr–Schild form).
   - **Limits of Result 1:**
     - It covers **only time-symmetric, conformally flat vacuum initial data** ($K_{ij}=0$, $h_{ij}=\Phi^4\delta_{ij}$), not general vacuum initial data or generic four-dimensional vacuum spacetimes.
     - Formula (1) applies **only to finite point-charge superpositions** $\Phi = 1 + \sum_\alpha c_\alpha / |x-a_\alpha|$; for general positive harmonic functions $\Phi$, the slice Weyl formula retains the second-derivative term $-2\Phi^{-1}\partial v$.
     - The additive **normalization of $\Phi$** (equivalently, its value at a reference point or asymptotic normalization $\Phi \to 1$ at infinity) is required as extra data beyond the Maxwell field strength $F = dA$ alone.
     - It provides **no gauge-theory description away from the initial slice**; spacetime evolution off the slice is supplied solely by the nonlinear vacuum Einstein Cauchy theorem rather than by Maxwell dynamics.

2. **Curved-space chiral curvature-square rewriting (Section 3):** Building directly on two established results—Cheung and Mangan's observation (`arXiv:2108.02276`, Section 4.4.3) that any vacuum spacetime's spin connection and curvature form a Yang–Mills solution on that gravitational background, and the Capovilla–Dell–Jacobson (CDJ) pure-connection inversion $\Sigma = \Psi^{-1}F$ and $3\times 3$ Cayley–Hamilton identity (reviewed in Peldán, `arXiv:gr-qc/9305011`, Section 2.8, equations (2.196)–(2.197) and following)—Section 3 packages the nondegenerate chiral curvature into the bilinear curvature-square expression $C^+ = \sum_{ij} M_{ij} F^i \otimes F^j$ (Eq. (2)) with $M = (X - \frac{1}{2}\operatorname{tr}(X)I)/s$ fixed by the gauge curvature $F^i$, a volume form $\Omega$, and a branch choice $s = \det\Psi$, together with explicit inverse compatibility tests characterizing the restricted image.
   - **Limits of Result 2:**
     - It takes the **gravitational solution's own chiral spin connection and physical conformal geometry** (plus the volume form $\Omega$ and continuous branch sign) **as input**; it is not a flat-background double copy and cannot construct vacuum metrics from arbitrary Yang–Mills fields without imposing the restrictive chiral simplicity and metricity tests.
     - It requires an **invertible chiral curvature block** ($\det\Psi \neq 0$, equivalently $\det X \neq 0$), and therefore **excludes all degenerate chiral curvature loci**, including **Petrov types N, III, and O** as well as degenerate Petrov type I loci where one eigenvalue of $\Psi$ vanishes.

## 1. What is mapped on the initial slice

Use Lorentzian signature, zero cosmological constant, and vacuum. Mark a Cauchy hypersurface and spatial coordinates. Take a simply connected open set $U\subset\mathbb R^3$ and a positive harmonic function $\Phi$ with its additive normalization specified. On flat $\mathbb R\times U$ use
$$A=4(\Phi-1)\,dt.$$
Then $dF=0$ and $\partial_\mu F^{\mu\nu}=0$ for $F=dA$ precisely when $\Delta\Phi=0$. Work in the indicated gauge, or equivalently prescribe the field strength $F$ together with the additive normalization of $\Phi$ (its value at one point or at infinity) as extra data. This Abelian field embeds in a fixed one-dimensional subalgebra of ordinary Yang–Mills.

On the gravitational side take time-symmetric, conformally flat vacuum initial data
$$h_{ij}=\Phi^4\delta_{ij},\qquad K_{ij}=0.$$
The momentum constraint vanishes identically and the Hamiltonian constraint is $R(h)=-8\Phi^{-5}\Delta\Phi=0$. By the vacuum Cauchy development theorem (e.g., Choquet-Bruhat–Geroch; constructive proof in Sbierski, `arXiv:1309.7591`), these data determine a unique maximal globally hyperbolic vacuum development up to marked isometry. Conversely, any marked vacuum development whose marked slice is time-symmetric and conformally flat recovers the electrostatic field $F=dA$ together with the normalization of $\Phi$. This is strictly an **initial-data correspondence** on the marked slice: it supplies no flat-space gauge-theory description away from the slice and does not identify the flat and gravitational time evolutions.

With the convention in which the initial electric Weyl tensor is $E_{ij}={}^{(3)}R_{ij}$ at $K=0$, the magnetic Weyl tensor vanishes on the slice ($B_{ij}=0$) by the Codazzi equation. Write $v=d\Phi$ and take trace-free parts in $\delta$. Standard conformal transformation of the three-dimensional Ricci tensor gives the entire free Weyl curvature on the slice for any positive harmonic $\Phi$:
$$E=-2\Phi^{-1}\partial v+6\Phi^{-2}(v\otimes v)_{\rm TF}.$$
Note that for a general positive harmonic $\Phi$, this expression still contains the second derivative $\partial v$.

Now specialize to finite point-charge (Brill–Lindquist) superpositions on $U$ punctured at finitely many distinct points $a_\alpha$:
$$u_\alpha=c_\alpha/|x-a_\alpha|,\quad c_\alpha>0,\quad
\Phi=1+\sum_\alpha u_\alpha,\qquad v_\alpha=du_\alpha.$$
The individual fields are separated by their poles together with the decay condition $\Phi\to 1$ at infinity. The Coulomb identity
$\partial^2 u_\alpha=3(v_\alpha\otimes v_\alpha)_{\rm TF}/u_\alpha$
eliminates the second derivative and yields
$$
 E=6\left[\frac{v\otimes v}{\Phi^2}
     -\sum_\alpha\frac{v_\alpha\otimes v_\alpha}{\Phi u_\alpha}\right]_{\rm TF}. \tag{1}
$$
Formula (1) holds only for these point-charge superpositions (and still uses the additive normalization $\Phi \to 1$ fixed above). In coordinate components $v_{\alpha i}=F^\alpha_{it}/4$, so only quadratic products of source-free flat Coulomb field strengths and the harmonic scalar data $u_\alpha,\Phi$ occur; the cross terms among distinct centres are essential. In an orthonormal gravitational frame on the slice, the right-hand side acquires $\Phi^{-4}$. Together with $B=0$, this fixes the initial Weyl tensor on the slice.

For one centre $c=m/2$, the data are the isotropic Schwarzschild Einstein–Rosen bridge. On the outer end, use the standard Schwarzschild identification with areal radius $R=r(1+m/(2r))^2$ on the gravitational side. The flat field on its own radial coordinate is the Coulomb field with potential $2m\,dt/r$, which matches the Schwarzschild Kerr–Schild single copy up to adding the exact one-form $\pm 2m\,d\log r$ on the flat side. No identification of isotropic and areal metric components is implied. Formula (1) in the orthonormal frame gives the exact Schwarzschild electric Weyl eigenvalues $(-2,1,1)m/R^3$.

## 2. A nonsymmetric Petrov type I test

Take the three coordinate unit vectors $e_1,e_2,e_3$ as centres with strengths $c_1=1, c_2=2, c_3=3$. At $x=0$ one has $\Phi=7$, $v=(1,2,3)$, and
$$49 E=\begin{pmatrix}20&12&18\\12&-4&36\\18&36&-16\end{pmatrix}.$$
The determinant of $E$ is $-16/343$ and its cubic characteristic discriminant is $105629184/40353607 > 0$. Passing to an orthonormal frame for $h$ only rescales the matrix by $\Phi^{-4}$ at $x=0$. Thus $E+iB$ has three distinct nonzero real eigenvalues on an open neighborhood of $x=0$, so the maximal vacuum development is algebraically general (**Petrov type I**) near this point. In particular, it cannot admit a single flat-background vacuum Kerr–Schild representation there: for a vacuum Kerr–Schild metric with nonzero scalar profile, contracting the vacuum Einstein equations with the null Kerr–Schild vector forces it to be geodesic and hence a repeated principal null direction, restricting the spacetime to Petrov type II or more special (cf. Ortaggio, Pravda, and Pravdová, `arXiv:0808.2165`).

A local spacetime Killing field induces a spatial Killing field $X$ and a lapse $N$ satisfying the Killing initial-data (KID) equation $D_i D_j N = N R_{ij}$ on the time-symmetric slice. In three dimensions, conformal flatness and scalar flatness ($R=0$) imply $D_k R_{ij} = D_i R_{kj}$ by vanishing of the Cotton tensor. Differentiating the lapse equation, antisymmetrizing the first two derivatives, and applying the three-dimensional Ricci decomposition yields, in an orthonormal Ricci eigenbasis with eigenvalues $\lambda_i$, the $kii$ ($k\neq i$) components
$$(2\lambda_i+\lambda_k)D_k N=0.$$
Indeed the commutator on the gradient contributes $-(\lambda_k+\lambda_i)D_k N$, while differentiating the right-hand side gives $\lambda_i D_k N$. Because $\lambda_1,\lambda_2,\lambda_3$ are distinct and sum to zero, $2\lambda_i+\lambda_k$ cannot vanish for both choices of $i\neq k$, forcing $D_k N=0$ throughout the patch. The lapse equation $N R_{ij}=0$ then forces $N=0$.

For the spatial Killing vector $X$, since $h=\Phi^4\delta$ is conformally flat, $X$ is a local Euclidean conformal Killing field on $U$, hence a sum of translation, rotation, dilation, and special conformal terms (differentiating the conformal Killing equation twice makes the conformal factor $\sigma$ affine). If $\mathcal L_X\delta=2\sigma\delta$, then $\mathcal L_X h=0$ gives $2 X(\Phi)+\sigma\Phi=0$, which extends real-analytically across the connected punctured domain $\mathbb R^3\setminus\{e_1,e_2,e_3\}$. Near infinity $X=O(r^2)$ and $\partial\Phi=O(r^{-2})$, so the linear part of $\sigma$ vanishes; then $X=O(r)$ forces the constant part of $\sigma$ to vanish as well. Thus $X$ is a Euclidean Killing vector. Matching the leading directional singularity at each pole forces $X(a_\alpha)=0$ for $\alpha=1,2,3$. A Euclidean Killing field fixing three noncollinear points vanishes identically. Hence $(X,N)=(0,0)$ locally on the slice; the Killing equations fix the normal derivatives on the slice, and Killing transport forces the spacetime Killing vector to vanish in a neighborhood of the test point.

## 3. Curved-space chiral curvature-square rewriting: prior work and added packaging

### 3.1 Prior work credited

The two core ingredients of the curved-space Yang–Mills / pure-connection construction in this section are **already established in the literature**, and no priority is claimed for either:

1. **Spin connection as a curved-background Yang–Mills solution (Cheung and Mangan, `arXiv:2108.02276`, Section 4.4.3):** Cheung and Mangan already observed that for *any* vacuum solution of general relativity, interpreting the spacetime spin connection and Riemann curvature tensor as a gauge field and field strength automatically solves the Yang–Mills equations on the background spacetime defined by that gravitational solution. As they explicitly emphasize, this map takes the gravitational solution's own geometry and spin connection as input and does not invert to arbitrary Yang–Mills solutions (it applies in reverse only when the gauge field coincides with the background spin connection).
2. **Inversion $\Sigma = \Psi^{-1}F$ and $3\times 3$ Cayley–Hamilton elimination (Capovilla–Dell–Jacobson formalism; Peldán, `arXiv:gr-qc/9305011`, Section 2.8, equations (2.196)–(2.197)):** In the Plebański / Capovilla–Dell–Jacobson (CDJ) pure-connection formulation (Capovilla, Dell, and Jacobson 1989; Capovilla, Dell, Jacobson, and Mason 1991; reviewed in Peldán, `arXiv:gr-qc/9305011`, Sections 2.7–2.8; see also Krasnov, `arXiv:gr-qc/0703002`), eliminating the self-dual two-form $\Sigma^i$ from the Plebański equation of motion $F_{\gamma\delta i} + 2\Psi_{ij}\Sigma^j_{\gamma\delta} = 0$ (Peldán Eq. (2.196), up to normalization convention) under the assumption that $\Psi_{ij}$ is invertible already gives $\Sigma^i_{\alpha\beta} = -\frac{1}{2}(\Psi^{-1})^{ij}F_{\alpha\beta j}$ (Peldán Eq. (2.197)), and applying the $3\times 3$ traceless Cayley–Hamilton identity already expresses $\Psi^{-1}$ in terms of $\Omega^{ij} - \frac{1}{2}\delta^{ij}\operatorname{Tr}\Omega$ up to a scalar density factor (with the Urbantke formula in Section 2.7 recovering the conformal metric).

### 3.2 What this section adds (and its exact scope)

What this section adds is strictly a self-contained **packaging** of those known relations into a bilinear curvature-square formula $C^+ = \sum_{ij} M_{ij} F^i \otimes F^j$ (Eq. (2)) with the scalar factor $s = \det\Psi$ fixed explicitly from a prescribed volume form $\Omega$ and continuous branch choice, an explicit listing of the inverse compatibility tests characterizing the restricted image, and verification that the nondegeneracy hypothesis holds on the nonsymmetric Petrov I three-centre slice of Section 2.

### 3.3 Explicit formulas and inverse compatibility tests

Use the complex chiral spin connection $A^i$ on the self-dual bundle, locally with gauge group $SO(3,\mathbb C)$, on the **physical** conformal manifold of a vacuum metric. Work in a chiral basis of self-dual two-forms $\Sigma^i$ normalized by
$$\Sigma^i\wedge\Sigma^j=\delta^{ij}\Omega$$
for the corresponding fixed complex multiple $\Omega$ of the oriented spacetime volume form. In standard chiral curvature block conventions for a vacuum metric,
$$F^i=\Psi^i{}_j\Sigma^j,\qquad \Psi^T=\Psi,\quad \operatorname{tr}\Psi=0,$$
since the mixed (self-dual/anti-self-dual) curvature block is trace-free Ricci and $\operatorname{tr}\Psi$ is proportional to the scalar curvature. Thus $*F=iF$ (in the chosen chirality convention) and $D_A*F = i D_A F = 0$ by the Bianchi identity—reproducing the full nonlinear Yang–Mills equation on the gravitational background, in agreement with Cheung and Mangan (`arXiv:2108.02276`, Section 4.4.3). The complex-conjugate sector supplies the real Lorentz connection interpretation.

Restrict to an open patch where the chiral curvature block is **invertible** ($\det\Psi \neq 0$). Define
$$X^{ij}=\frac{F^i\wedge F^j}{\Omega},\qquad
M=\frac{X-\tfrac12 \operatorname{tr}(X)\,I}{s},\qquad s^2=\det X,$$
fixing the continuous sign branch $s=\det\Psi$ at one point. Since $X=\Psi^2$ and $\operatorname{tr}\Psi=0$, the $3\times 3$ Cayley–Hamilton identity $\Psi^3 - \frac{1}{2}\operatorname{tr}(\Psi^2)\Psi = (\det\Psi)I$ gives $M=\Psi^{-1}$ (equivalently the CDJ inversion of Peldán, `arXiv:gr-qc/9305011`, Eqs. (2.196)–(2.197) and following, with the scalar factor normalized directly by $\Omega$ and the sign branch $s$). Substituting $\Sigma = MF$ into the self-dual Weyl curvature kernel on bivectors yields the bilinear curvature-square packaging
$$
 C^+ = \sum_{ij}\Psi_{ij}\,\Sigma^i\otimes\Sigma^j
     =\sum_{ij}M_{ij}\,F^i\otimes F^j . \tag{2}
$$
Including the conjugate sector recovers the real Weyl tensor. Orthogonal chiral frame changes cancel, and once $(A^i,\Omega)$ and the branch $s$ are given on the nondegenerate locus, both $M$ and $\Sigma=MF$ are algebraically determined from $F^i$ and $\Omega$ without inputting $\Psi$ separately.

**Excluded degenerate spacetimes and loci.** Because $M=\Psi^{-1}$ requires $\det\Psi \neq 0$ (equivalently $\det X = (\det\Psi)^2 \neq 0$), formula (2) and the CDJ inversion **do not apply wherever $\det\Psi = 0$**. In the Petrov classification of the traceless symmetric $3\times 3$ matrix $\Psi$, every nilpotent Weyl block has all eigenvalues zero and hence $\det\Psi = 0$: this **excludes all Petrov type N, Petrov type III, and Petrov type O (flat) spacetimes**, as well as any degenerate Petrov type I locus with eigenvalues $(\lambda,-\lambda,0)$. (By contrast, nondegenerate Petrov type I, II, and D loci have $\det\Psi \neq 0$; in particular, the three-centre Petrov I example of Section 2 has $\det E = -16/343 \neq 0$ at $x=0$, so invertibility holds on a spacetime neighborhood of that slice point.)

**Inverse compatibility tests.** To exhibit how restrictive the image of this curved-space rewriting is, start from an $SO(3,\mathbb C)$ connection $A^i$ and volume form $\Omega$ with $\det X \neq 0$ and a chosen root $s$, form $M$ and $\Sigma = MF$, and impose:
1. $M$ is invertible and $\operatorname{tr}(M^{-1}) = 0$;
2. $\Sigma^i = M^i{}_j F^j$ satisfies the simplicity relations $\Sigma^i\wedge\Sigma^j = \delta^{ij}\Omega$ and defines a real Lorentzian tetrad with the prescribed orientation and volume;
3. $D_A\Sigma^i = 0$ (torsion-free compatibility).

Condition (3) uniquely identifies $A^i$ with the chiral Levi-Civita connection of the metric defined by $\Sigma^i$: writing $a^i$ for the difference one-form gives the twelve linear equations $\epsilon^i{}_{jk}a^j\wedge\Sigma^k = 0$; applying the Hodge star yields $\epsilon_{ijk}J_k a_j = 0$ for normalized chiral endomorphisms $J_i J_j = -\delta_{ij} + \epsilon_{ijk} J_k$, whose first two equations express $a_1, a_2$ in terms of $a_3$ and whose third gives $2 a_3 = 0$ up to sign, forcing $a^i = 0$. Because $F^i = (M^{-1})^i{}_j \Sigma^j$ is then purely self-dual with symmetric trace-free block $\Psi = M^{-1}$, the Ricci tensor vanishes. Conversely, every vacuum metric on a patch with $\det\Psi \neq 0$ satisfies conditions (1)–(3).

As this inverse test confirms, Section 3 is strictly a curved-space, background-dependent rewriting restricted to nondegenerate chiral curvature blocks; it does not provide a flat-background local Yang–Mills double copy for generic vacuum spacetimes, a BCJ amplitude relation, or a construction of vacuum metrics from arbitrary Yang–Mills solutions.
