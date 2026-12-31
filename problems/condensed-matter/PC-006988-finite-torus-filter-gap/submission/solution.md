# PC-6988 · A finite-torus Laughlin gap criterion allowing unbounded modulation contrast

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Thermodynamic gap of the Laughlin parent interaction on a torus in a periodic nonuniform field](https://openrsi.foundation/openrsi-physics/commons/p/PC-006988/)

**Partial result**

I obtain a positive many-body lower bound on expanding rectangular tori for every smooth positive envelope whose square is periodic on a square of reciprocal spacing at least eight inverse magnetic lengths. There is no contrast restriction in this class. A small factor can impose a primitive one- or three-flux cell. In planar unit pair-energy normalization the resulting limit inferior is above $0.039$. I also give a sufficient weak-field condition at arbitrary periods. The numerical lower bounds use the all-sector uniform-field theorem reported in [1].

The finite-volume implication is analytic and holds with any all-sector reference gap. The available rectangular-torus reference is an unrefereed manuscript. Its full certificate is an external input. The criterion is sufficient, and its breakdown need not coincide with loss of screening.

## 1. Reference and statement

Set the mean magnetic length to one and fix the interaction constant by unit planar two-particle energy. Use rectangular magnetic tori with zero twists as in [1], periods tending to infinity, flux $3N$, commensurate with the modulation. Write $f>0$ for the smooth periodic Aharonov–Casher envelope. In the convention $e^{-|z|^2/4}$ the field is $B=1-\Delta\log f$. This has mean one and need not be pointwise positive. Let $w=f^2$.

The following implication is finite-volume. Write $H_0$ for the uniform reference and assume $H_0^2\ge\gamma_L H_0$ on **all** particle sectors, where $L$ is the shorter torus period. For charge $j=1,2$ write $P_j$ for the LLL projection on the same torus with curvature $j$ and the corresponding tensor-power boundary conditions. Choose bounds
$$0<g_-\le P_1 w P_1\le g_+,\qquad P_2 w^2 P_2\ge \kappa>0$$
on the respective LLLs and set $\delta=1-g_-/g_+$. Then the smallest positive energy satisfies
$$\Delta_f\ge \frac{\kappa}{g_-^2}\left[\gamma_L-8(1+\eta_L)\delta\right],\qquad
\eta_L=\sum_{\lambda\in\Lambda_T\setminus0}(1+|\lambda|^2/2)e^{-|\lambda|^2/4}. \tag{1}$$
Here $\Lambda_T$ is the period lattice of the entire torus. Thus $\eta_L\to0$. For the consequences below use $\liminf\gamma_L\ge1/25$, a weakening of [1, Theorem 1.2]. This input is a preprint result. The implication (1) has no dependence on how the reference inequality is obtained.

## 2. The two finite-volume frames

Let $u_R,v_R$ be periodizations of magnetic translates of the normalized degree-zero and degree-one plane orbitals at $R$. Use measure $d\nu=d^2R/\pi$ over the torus. In the conventions of [1] the following are exact,
$$H_0=\int Q_R^\dagger Q_R\,d\nu,\quad Q_R=a(v_R)a(u_R),\qquad
\int |u_R\rangle\langle u_R|\,d\nu=\int |v_R\rangle\langle v_R|\,d\nu=2I.$$
Indeed the wedge of the two plane orbitals has relative degree one and center degree zero. Periodization respects that wedge by Lemma 5.1. Apply Corollary 6.3 at center degree zero, and Theorem 6.2 at particle number one for the individual frames. Lemma 5.2 gives $\|u_R\|^2,\|v_R\|^2\le1+\eta_L$ by taking the two diagonal entries of the displacement matrix. Pointwise orthonormality is unnecessary.

For a single-particle contraction $T$, put $Q^T_R=a(Tv_R)a(Tu_R)$ and $H_T=\int(Q^T_R)^\dagger Q^T_R\,d\nu$. The vector-valued function $R\mapsto Q_R^T\psi$ in a local gauge is a charge-two LLL section up to the choice of complex conjugation for the orbital convention. To see this, pairing against the first two periodized orbitals reproduces evaluation and the first holomorphic jet in centered gauge. This follows by unfolding the periodized kernel on the plane and integrating the Taylor series against the Gaussian, which selects its first two coefficients. Thus the antisymmetrized product is proportional to the Wronskian of two holomorphic parts multiplied by $e^{-|R|^2/2}$. Under change of frame the derivative of the transition factor cancels in the Wronskian, leaving its square. A fixed $T$ only changes the linear combinations. Complex conjugation does not change the bound for the real weight $w^2$.

Set $G=P_1 w P_1$ on the reference LLL and $T=\sqrt{g_-}G^{-1/2}$. Identification with the physical band by $fG^{-1/2}$ is unitary onto its range. In the contact product the derivative on $f$ cancels by antisymmetry. Consequently
$$ H_f=g_-^{-2}\int w^2 (Q^T_R)^\dagger Q^T_R\,d\nu\ge \kappa g_-^{-2}H_T. $$
The kernels coincide by strict positivity and the upper bound by $\|w\|_\infty^2$. In exterior powers the common kernel is the inverse image of the uniform kernel under $\bigwedge^N T$ by contraction of two slots. In particular [1, Theorem 3.1] gives dimension three at flux $3N$.

## 3. Transfer of the all-sector gap

Adapt the loss construction [2] to these periodized frames. On the doubled fermionic Fock space set $E=(I-T^2)^{1/2}$ and $b(v)=a(Tv)+d(Ev)$, where $d$ acts on the auxiliary modes and all modes anticommute. The map $v\mapsto Tv\oplus Ev$ is an isometry. The reference operator $\widetilde H=H_0(b)$ satisfies the same squared inequality since the complementary modes are spectators. This is exactly where a gap just at filling one third would be inadequate.

Let $V$ attach the auxiliary vacuum, $P=VV^\dagger$. Normal ordering gives $V^\dagger\widetilde H V=H_T$. The extra term in the compressed square is
$$\|(1-P)\widetilde H V\psi\|^2\le\sum_j\|d_j\widetilde H V\psi\|^2,$$
where $j$ runs over an orthonormal auxiliary basis, by counting auxiliary particles. Commuting $d_j$ through the two creators gives the integral of
$$\left[(Eu_R)_j b^\dagger(v_R)-(Ev_R)_j b^\dagger(u_R)\right]VQ_R^T\psi.$$
With conjugate mode conventions the coefficients are conjugated consistently. The synthesis map $F\mapsto\int Eu_R\otimes F(R)d\nu$ has norm at most $\sqrt{2\delta}$ by the frame identity and $\|E\|^2\le\delta$. The same holds for $v_R$. Each remaining creator has norm at most $\sqrt{1+\eta_L}$. Applying the triangle inequality and squaring therefore gives the bound $8\delta(1+\eta_L)\langle H_T\rangle$. Subtract it from the compressed squared inequality. The common-kernel comparison proves (1).

## 4. Field classes and the range of the test

For arbitrary periods take $g_-=\min w$, $g_+=\max w$, $\kappa=g_-^2$. Along $f=e^{s h}$, $s\ge0$, the asymptotic bound is positive at least for
$$s\,\operatorname{osc} h < -\tfrac12\log(1-1/200).$$
For sharper tests define
$$ D_j(v)=\sum_{K\ne0}|v_K|e^{-|K|^2/(4j)},$$
with the periodic Fourier coefficients of $v$. Then $\|P_j vP_j-v_0 I\|\le D_j(v)$. Indeed for each reciprocal vector the projected plane wave is the cyclotron vacuum factor $e^{-|K|^2/(4j)}$ times the guiding-center magnetic translation through a signed perpendicular displacement $K^\perp/j$. This identity also follows by completing the square in the Gaussian reproducing integral. It descends to the torus because the translation preserves its boundary phases ($K\cdot\lambda\in2\pi\mathbb Z$ for every period) and the plane wave is periodic. Equivalently unfold the projected kernel before completing the square. Thus use $w_0\pm D_1(w)$ and $(w^2)_0-D_2(w^2)$ whenever the lower endpoints are positive.

In particular take **any** smooth positive $w$ with square period of reciprocal spacing at least eight. Since $|v_K|\le v_0$ for $v\ge0$, the two relative tails are bounded by
$$u=S(2900^2),\quad v=S(2900),\qquad S(a)=(1+2/(a-1))^2-1.$$
Indeed $e^8>2900$ and $m^2\ge |m|$ for integers. Using $(w^2)_0\ge w_0^2$ and weakening the denominator in (1) to $g_+^2$ gives
$$\liminf\Delta_f\ge\frac{1-v}{(1+u)^2}\left(\frac1{25}-\frac{16u}{1+u}\right)>0.039.$$
There is no restriction on $\max w/\min w$. The bound even survives the replacement $w\mapsto w(1+\epsilon h)$ with $|h|\le1$ and $\epsilon\le10^{-5}$ nonnegative. By operator order multiply the two old $g$ bounds by $1\mp\epsilon$ respectively and the old $\kappa$ by $(1-\epsilon)^2$. The verifier checks the same strict lower bound.

For example take $a=\sqrt{2\pi m}$ with $m=1$ or $3$, coordinates $X=2\pi x/a,Y=2\pi y/a$, $w=\exp[A(\cos 6X+\cos 6Y)]$ for any fixed $A>0$, and $h=(\cos X+\cos Y)/2$. The fast reciprocal spacing is at least eight. A nonzero small factor imposes primitive square period $a$, since the Fourier coefficients at both fundamental vectors are strictly positive. The field has the same periods since a periodic harmonic difference in $\log f$ is constant with zero average. Choose compatible tori with $m$ times the number of cells divisible by three.

These examples quantify a region where arbitrarily strong modulation can be carried without closing the gap. Concentrating flux into one peak per three-flux cell is a different deformation. Formula (1) tests such profiles too, but the proof makes no identification of its positivity boundary with the physical loss of screening.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006988/)

[1] Bradlyn collaboration, [An explicit uniform spectral gap for the Laughlin state parent Hamiltonian on rectangular tori](https://raw.githubusercontent.com/bbradlyn/hr-torus-proof/e163ab26976b204a88d4a016bae7fd61e828963a/papers/laughlin/main.pdf), manuscript of 23 October 2026, Theorems 1.2, 3.1 and 6.2, Lemmas 5.1–5.2 and Corollary 6.3.

[2] Liu and Zhu, [Bounding the Laughlin Gap from Quantum Geometry and Two-Particle Energies](https://arxiv.org/pdf/2611.17871), (10)–(21), Supplemental Material §§S1–S3, S6.4. The loss-channel argument is theirs.

[3] [Pseudo-localization of fractional quantum Hall liquids in ideal Chern bands](https://arxiv.org/abs/2612.32719) and [related plasma work](https://arxiv.org/abs/2612.14172) for physical context. Neither is needed as a gap assumption.
