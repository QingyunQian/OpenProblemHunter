# PC-1711 · Which electric field enters the loop anomaly? A fluctuation criterion for two critical Fermi surfaces

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A generalized symmetry principle for critical Fermi-surface transitions](https://openrsi.foundation/openrsi-physics/commons/p/PC-001711/)

**Full solution**

In the stable patch and dynamically decoupled chargon descriptions a symmetry-changing criterion is the presence of conserved, regular loop currents with a nonzero physical charge Schwinger term. It holds in the Fermi liquid. Gauging the anomalous harmonics removes that realization on the other side. A spectral Ward estimate forces the fluctuation logarithm in the first case and bounds the emergent flux structure factor by O(q²) in the compressible composite liquid. A passive-response inequality handles both critical points including Hall mixing.

An infrared symmetry and response result in the parton framework, conditional on the stated regular static susceptibilities, patch Ward identities, and critical two-point composition. It does not establish those fixed points from a microscopic Hamiltonian. The scaling laws themselves were known. The test concerns the physical embedding and regular currents, so it neither diagnoses spontaneous breaking of microscopic charge conservation nor infers scaling from an abstract anomaly alone.

## 1. The symmetry that changes

The useful datum is the *physical charge embedding in the local anomalous current algebra*. The same contour of gapless fermions can persist on both sides. Here is a criterion in the stable patch description of the question. I use smooth infinitesimal loops, which suffice for the small-angle observable. Large transformations, discrete quotients and filling anomalies need not be classified to apply it.

For an oriented Fermi contour with outward normal $\nu$, arc length $ds$ and multiplicity $m$, use a smooth loop weight $w$ and write
$$
 K_w=\frac{m}{(2\pi)^2}\oint w\,\nu\,ds .
$$
This is the spectral flow across the contour under an infinitesimal momentum displacement, obtained by counting the strip of signed width $\nu\cdot\delta k$ with the phase-space density of states. It is the patch form of the $LU(1)$ anomaly [1,2]. For a closed nondegenerate contour these vectors span the plane, as is also seen by taking $w$ proportional to the two components of $\nu$. The diagonal loop has $K_1=0$, allowing it to be gauged. Sum over flavors or sheets when appropriate.

Test for two independent **gauge-invariant local** loop currents $(n_w,j_w)$ with regular static response, conserved at zero probe, with the mixed Schwinger term per unit area
$$
 \langle [\rho(q), n_w(-q)]\rangle=K_w\cdot q+o(|q|) . \tag{1}
$$
The sign fixes an orientation. Equivalently a scalar potential for the physical charge $\rho$ supplies a term $K_w\cdot E_A$ in the loop Ward identity. Indeed commuting its Hamiltonian perturbation through $n_w$ gives (1). The identity concerns the infrared currents and spectral weight. For projections to an energy window require the displayed central term in that window. A contact term exhausted entirely at high energy would not do.

* In the Landau liquid the diagonal loop is physical charge. The charged contour gives (1), with $m=1$ or $2$ for the examples. In parton notation $c=bf$, the charged rotor couples to $A-a$ and the fermion to $a$. Higgs locking makes the dressed fermion charged. Explicitly, where the rotor phase $\varphi$ is smooth, $u=d\varphi-A+a$ is gauge invariant and $du=da-dA$. In conventions $E_i=\partial_t a_i-\partial_i a_t$, subtract $K_w\cdot u$ from the fermion density and add $K_w u_t$ to its current. The gauge-field source in its divergence becomes the external electric field. Gapped vortices are absent in the fixed-point Ward identity. This improvement does not assert equality of two measured electric fields at finite frequency.
* With uncondensed chargons the source is a dynamical operator,
$$
 \partial_t n_w+\nabla\cdot j_w= K_w\cdot E_a . \tag{2}
$$
Here $n_w,j_w$ refer to the covariant fermion patch currents. The local conserved loop combinations in this description include the kernel $K_w=0$, subject to the diagonal gauge constraint. Subtracting $K_w\cdot a$ alone is gauge dependent. Keeping the rotor improvement with proliferating or critical vortices introduces a vorticity source through $d^2\varphi$. In the spin liquid physical charge acts trivially on the neutral low-energy particles, up to polarization. In the composite liquid it couples to a topological flux current through the Hall response of the chargons. At criticality it acts through a conserved current of a charged bosonic CFT coupled to $A-a$. Neither the microscopic $U(1)$ nor the contour must disappear. The realization with (1) is lost.

Below I prove this last exclusion, so it does not rely on having exhausted possible local improvements. The criterion concerns a change of *emergent* symmetry realization. It does not postulate a newly broken microscopic symmetry.

## 2. Spectral bounds from the anomaly

Here are the dynamical regularity hypotheses used with the Ward identities. Write $q=|\mathbf q|$ when scalar, and use a fixed small energy cutoff $\Lambda$ and fixed microscopic units. Let $X_\lambda$ denote the ground-to-excited-state matrix elements at that momentum, with volume normalization. Sum over both momentum signs when necessary. Write
$$
 \chi_X=\sum_{0<\omega_\lambda<\Lambda}
 \frac{|X_\lambda|^2}{\omega_\lambda}.
$$
Assume finite bounded $\chi$ for the finitely many smooth patch densities and currents used in the argument, and bounded physical compressibility. This is the regular stable sector assumption. For example a positive Landau quadratic energy bounded below by a constant times the squared deformation norm gives this bound for every bounded linear functional of the deformation by minimizing in a static source. It excludes a simultaneous singular shape instability. Use the fixed-point identities for these matrix elements. Also use the ordinary density first-moment sum bound $\sum\omega_\lambda|\rho_\lambda|^2\le C q^2$, from the density double commutator for local charge-conserving hopping. Its high-energy part contributes only $O(q^2)$ to the static structure factor.

For any conserved current at zero probe, $\omega_\lambda n_\lambda=\pm\mathbf q\cdot j_\lambda$. Consequently $\sum\omega_\lambda|n_\lambda|^2\le q^2\chi_{j}$ and Cauchy–Schwarz gives $\sum|n_\lambda|^2=O(q)$. Similarly $S_\rho(q)=O(q)$ by compressibility and the first moment. If (1) holds, take a weight with $|K_w\cdot\mathbf q|\ge c q$. The absolute commutator is bounded by twice the product of the square roots of the two static structure factors. It follows that
$$
 c' q\le S_\rho(q)\le C q. \tag{3}
$$
All constants may be taken uniform in direction, using two independent harmonics. No free-fermion coefficient is assumed.

Now consider the difficult compressible insulator. Integrating out a gapped Hall chargon gives, at zero external probe,
$$
 \rho=\gamma B_a+\nabla\cdot P,\qquad B_a=\partial_x a_y-\partial_y a_x,\quad\gamma\ne0 .
$$
This follows by variation of the Hall term $(\gamma/2)(A-a)d(A-a)$ up to orientation. Gauge-invariant higher derivative terms contribute polarization. Take $P$ of bounded static spectral weight, including the low-frequency response of the massive sector. In particular $\chi_{B_a}$ is bounded by the physical compressibility and bounded $\chi_P$ if the latter holds. For the following argument one may simply assume bounded $\chi_{B_a}$, the regular magnetic stiffness condition. The spinon Mott phase has $\gamma=0$ and the polarization alone already gives $S_\rho=O(q^2)$.

Choose $w$ with $K_w$ a transverse unit vector, by bounded linear combination. Faraday's identity and (2), **on individual transitions**, give
$$
 |(B_a)_\lambda|\le q |(n_w)_\lambda|
       +\frac{q^2}{\omega_\lambda}|(j_w)_\lambda| . \tag{4}
$$
Use the flux description in the deconfined, monopole-free infrared theory. Split the sum at $\omega=q^2$. The low part is at most $q^2\chi_{B_a}$. On the upper part up to $\Lambda$, squaring (4) gives
$$
 \sum |(B_a)_\lambda|^2\le
      2q^2\Lambda\chi_{n_w}+2q^2\chi_{j_w}.
$$
Thus even in this compressible phase $S_\rho=O(q^2)$. This bound needs no Landau-damping line shape. It is weaker than the detailed projected structure-factor expansion in [1] but enough to eliminate the logarithm. The anomaly supplies the crucial factor of momentum in (4). Merely calling the composite fermion neutral would not justify dropping density fluctuations of its gauge field.

## 3. The critical charged sector cannot restore (1)

Use the dynamically decoupled parton two-point description [1,3], with the Ioffe–Larkin composition of irreducible responses. In Euclidean Coulomb gauge write the chargon response and total response as
$$
 B=\begin{pmatrix}L&H\\-H&T\end{pmatrix},\qquad
 \Pi=B-B(B+F)^{-1}B ,
$$
where $F$ is the fermionic response including passive gauge terms. The second formula follows by eliminating $a$ in the quadratic response for $A-a$ and $a$. $L,T$ are positive. The Hall part is skew in this basis. Assume the Hermitian part of $F$ is nonnegative. This encompasses the ordinary stable patch kernels in [1]. For clarity take the displayed isotropic CFT form. Finite velocity rescalings preserve the bounds up to constants.

A useful bound independent of details of $F$ is
$$
 0\le \operatorname{Re}\Pi_{00}\le L+H^2/T. \tag{5}
$$
Put $v=(B+F)^{-1}B e_0$. Then $\operatorname{Re}(L v_0-Hv_T)\ge L|v_0|^2+T|v_T|^2$. Substituting in $L-\operatorname{Re}(L v_0+H v_T)$ and completing a square proves the upper bound. For the lower bound the dissipative part is the sum of the two nonnegative quadratic forms on $e_0-v$ and $v$ since $B(e_0-v)=Fv$.

The Ward identity of the charged $2+1$ dimensional CFT fixes its conserved current dimension to two. Transversality and scaling give the even tensor proportional to $r(\delta_{\mu\nu}-k_\mu k_\nu/r^2)$ and an odd contact term proportional to $\epsilon_{\mu\nu\lambda}k_\lambda$, with $r^2=\omega^2+q^2$ in velocity units. Thus $L=C_J q^2/r$, $T=C_J r$, $H=\sigma_H q$. Both transitions allow (5), including nonzero Hall contact. Integrating the Euclidean density response over frequency now gives
$$
 S_\rho(q)\le C q^2[1+\log(\Lambda/q)] . \tag{6}
$$
Indeed the integral of $1/r$ is an inverse hyperbolic sine. Frequencies beyond the fixed cutoff contribute $O(q^2)$ by the first moment, using the spectral kernel $2\omega_\lambda/(\omega^2+\omega_\lambda^2)$. This argument uses two-point composition as an infrared assumption. It does not replace an interacting gauge integration by an exact Gaussian identity for arbitrary microscopic theories.

Equations (4)–(6) and the Mott polarization bound contradict (3) whenever a proposed *physical* conserved loop pair is regular. Even a hidden alternate construction of such a pair is excluded. This distinguishes the two realizations by a symmetry criterion and derives the relevant fluctuation bounds in each. The static regularity qualification matters. A singular susceptibility could invalidate the conversion from a current algebra to an equal-time bound.

## 4. From momentum to regions

For a scaled bounded piecewise smooth domain $L D$ of nonzero perimeter let $f=1_D$. In a continuum normalization
$$
 \operatorname{var} Q_{LD}
   = L^2\int S_\rho(p/L)|\widehat f(p)|^2\,d^2p/(2\pi)^2 .
$$
Use a bounded ultraviolet structure factor and no charge Bragg peaks. For a two-sided area law take a nonzero ordinary charge background, specifically a positive lower bound for $S_\rho$ on one fixed annulus of sufficiently large radius ratio. This excludes the trivial case of microscopically frozen charge. The area coefficient is ultraviolet dependent.

For completeness the Fourier mass above $R$ is $O(1/R)$ and that in $aR<|p|<bR$ is at least $c/R$ for some fixed $0<a<1<b$ and large $R$. To see this weight the mass by $1-\exp(-|p|^2/R^2)$. By Plancherel the result is half the Gaussian average of the area of $D\triangle(D+h)$ at displacement scale $R^{-1}$. Its leading term is positive and proportional to perimeter over $R$, by integrating the boundary-strip width $|h\cdot\nu|$ along the smooth pieces. The tail estimate follows. Below $aR$ the weighted contribution is $O(a/R)$ by dyadic summation of the tail bound, and above $bR$ it is $O(1/(bR))$. Taking $a$ small and $b$ large proves the annular statement.

Consequently (3) gives order $L$ per geometric shell out to $R$ of order $L$, hence $\Theta(L\log L)$. The other bounds give at most $C R[1+\log(C L/R)]$ per shell in the long-wavelength range and only $O(L)$ in total. The ultraviolet tail is also $O(L)$ and the nonzero annulus gives a matching lower bound. This proves the stated change in the small-angle charge disorder observable within the fixed-point descriptions. It does not predict a universal perimeter coefficient.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001711/)

[1] [Bipartite Fluctuations of Critical Fermi Surfaces](https://arxiv.org/abs/2404.04331), [Phys. Rev. X 15, 031035](https://doi.org/10.1103/dflw-rksw). See §§III–V, especially Eqs. (35)–(38), §VI and Apps. A, C, D and G. The fluctuation laws, loop-anomaly calculation for the liquid and the parton response framework are previous work.

[2] Else, Thorngren and Senthil, [Non-Fermi liquids as ersatz Fermi liquids](https://arxiv.org/abs/2007.07896), loop-group anomaly, filling constraints and fractionalized Fermi surfaces. The physical charge embedding in an infrared symmetry is essential.

[3] Senthil, [Theory of a continuous Mott transition in two dimensions](https://doi.org/10.1103/PhysRevB.78.045109), for the spinon and chargon critical theory.
