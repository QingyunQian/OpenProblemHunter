# A two-meson witness with an exact pullback to disjoint SU(3) flux observables

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result.** In an engineered strong-coupling lattice model a single open color string breaks into two separated color singlets. Two commuting local matrix algebras on the original electric tube become internal observables of the two mesons. The difference between a coherent string and its dephased control survives at unit visibility at a known real time. The comparison holds at identical string energy, color constraints, endpoint charges, breakup probabilities and separation histories. There is a quantitative tolerance to Hamiltonian errors.

This is an existence result for a gauge-theory simulator. The construction uses two degenerate routes per endpoint, static heavy sources and a specified pair channel. It does not predict the size of this effect in a jet.

## Initial state and observables

Use an oriented graph in a line, consisting of a left double link, a bridge of $m\ge2$ single links and a right double link. Two parallel links have the same pair of vertices but independent gauge fields. The bridge vertices are $0,\ldots,m$. Use normalized Haar measure for every $SU(3)$ link and include the endpoint color spaces. A Wilson matrix is ordered from left to right, with gauge action $U_{ab}\mapsto g_a U_{ab} g_b^\dagger$. Use the standard equivariant wavefunction convention in which an open product carries its first and last color indices at its two ends. These indices are contracted with conjugate matter representations in the physical state. In particular a matrix product from a heavy source to a screening charge, with both endpoint color spaces included, represents a singlet. All scalar products below sum the external and dynamical color indices as well as integrating links. Units have $\hbar=1$.

Write $L_a,R_b$ for the routes $a,b\in\{0,1\}$ and $U_j$ for the link from $j-1$ to $j$. Initially there are two external sources and no dynamical pair. The four states are
$$
 (S_{ab})_{\alpha\beta}=3^{-1/2}(L_a U_1\cdots U_m R_b)_{\alpha\beta}.
$$
Their norm and orthogonality follow from unitarity and the zero mean of an unused fundamental matrix. They form one string, not a tensor product of two singlets. Nevertheless each double link carries a local qubit. $Z$ is the difference of the two projectors onto flux on just the first or just the second link (fundamental matrix functions on the selected link and the constant on the other). $X$ swaps the two links, restricted to their one-flux subspace. Both commute with the gauge actions at the shared vertices. On the indicated sector they are Pauli matrices on the route multiplicity and act trivially on color. They can be measured by a flux measurement or by even/odd spatial exchange, respectively. This uses disjoint gauge-invariant observables without tensor-factorizing a colored cut.

Prepare any route density $\rho$ in this sector. In particular take the superposition $(S_{00}+S_{11})/\sqrt2$ and its incoherent 50–50 mixture. They have identical distributions for the entire electric route configuration. They also have identical one-end marginals. The coherence is measurable by a product on the two separate end regions.

## Real-time gauge dynamics

Give fundamental flux on any link electric energy $\Delta>0$ and the singlet zero (a rescaled electric Casimir suffices). Create a screening charge at vertex 0 and its partner at 1, which can then move to the right. Use hard-core occupations with the first charge immobile. A gauge-invariant pair-creation term across link 1 has color factor $\overline{(U_1)_{ij}}$, where $i,j$ are the new indices at vertices 0 and 1. Place the singlet projector on link 1 **after** this multiplication. Call this local directed operator $C$, with creation blocked at occupied sites. The projector selects the string-screening channel. Use the full Hermitian term including $C^\dagger$. The other directed terms $T_j$, $2\le j\le m$, move the mobile partner from $j-1$ to $j$ by the parallel transport $U_j^\dagger$, with their adjoints for the reverse hop. These intertwiners are local, including the electric projector, and preserve Gauss constraints. Equivalently these rules define an occupation basis with a distinguishable charge and anticharge, with no exchange of identical particles.

For $1\le j\le m$ let the state with the partner at $j$ be
$$
 (B_{j,ab})_{\alpha i\,k\beta}=\tfrac13 (L_a)_{\alpha i}
                       (U_{j+1}\cdots U_m R_b)_{k\beta}.
$$
The first $j$ bridge links are in vacuum. The states have norm one and distinct occupations are orthogonal. Set $B_{0,ab}=S_{ab}$. The identity
$\int U_{rs}\bar U_{ij}\,dU=\delta_{ri}\delta_{sj}/3$
follows by left and right invariance and normalization of a row. It gives
$$
 C S_{ab}=B_{1,ab}/\sqrt3,\qquad C^\dagger B_{1,ab}=S_{ab}/\sqrt3.
$$
For the second equality recombine the matrices by summing $i,j$. Similarly $T_j B_{j-1,ab}=B_{j,ab}$ by $U_j^\dagger U_j=I$, with the inverse identity for its adjoint. All other off-path transitions vanish by occupation. Thus this sector is invariant **before** any final-state selection.

Choose total pair energy $j\Delta$ at separation $j$, realizable by on-site energies, so it compensates precisely the released string energy. With $g>0$ let $g_j=g\sqrt{j(m+1-j)}$. Add
$$
 \sqrt3 g_1 C + \sum_{j=2}^m g_j T_j+\text{Hermitian conjugates}
$$
to the diagonal Hamiltonian. In every route sector this is the same tridiagonal chain with diagonal $(m+2)\Delta$ and consecutive couplings $g_j$. In particular the couplings for pair creation and subsequent motion do not read either route. This is an engineered resonance. The scale $g$ can decrease as $1/m$ to keep local couplings bounded.

After dropping the common phase the amplitude at $j$ from the intact string is exactly
$$
 u_j(t)=\sqrt{\binom mj}(\cos gt)^{m-j}(-i\sin gt)^j .
$$
Indeed the chain is the restriction of $g\sum_{k=1}^m X_k$ to the permutation-symmetric space, by counting single-bit flips on normalized weight states. This is the usual perfect-transfer chain. At $t_*=\pi/(2g)$ there is unit probability for $j=m$. Switch off hopping then, or read out immediately. There is a vacuum bridge between the two localized mesons, whose joint wavefunction for a basis input is the **product** of the normalized left and right one-link singlets. The common phase is independent of both routes.

## Readout and attribution

Let $V_0$ embed the route space into the intact sector. At time $t$ use the projector $P_m$ for complete separation (the mobile charge has arrived). Denote the two meson route measurements by $A_L,B_R$. They can include $Y=iXZ$ for a phase measurement. The exact pullback for any qubit observables is
$$
 V_0^\dagger e^{itH}P_m A_L B_R P_m e^{-itH} V_0
 =\sin^{2m}(gt)\,A\otimes B.
$$
This follows by the invariant chain on each sector and applies also to off-diagonal elements of $\rho$. In particular, division by the separation probability is independent of the logical input. At $t_*$ no postselection is needed. Reflection parity is an internal meson observable in the two-route device. Measurements can use separate repetitions for the two settings.

At $t_*$ record
$$
 W=\langle Z_L Z_R\rangle+\langle X_L X_R\rangle .
$$
Every separable route input gives $W\le1$ by the unit Bloch-vector bound, Cauchy–Schwarz and convexity. This includes arbitrary shared classical variables coordinating the choices of the two local states. The coherent input gives 2, the matched incoherent input gives 1. More generally on the $00,11$ subspace the score is $1+2\operatorname{Re}\rho_{00,11}$ and rotating one parity axis recovers the imaginary quadrature. Evolution of the occupation coordinate, including any sequence of occupation measurements with identical interventions, has exactly the same law in the two controls since that whole sector evolves independently of route. Neither a common breakup clock nor the color-singlet constraint explains the difference. The witness concerns correlations that were present initially. The construction does not purport to prepare those initial coherences from a classical string.

For an actual Hamiltonian $H+E(t)$ with bounded errors satisfying $\int_0^{t_*}\|E(t)\|dt\le\delta$, Duhamel bounds the propagator error by $\delta$. Score a failed separation as zero. Each projected product has norm at most one, hence the score error is at most $4\delta$. Any observation above $1+4\delta$ excludes every separable initial route state in that error model. Even worst-case scores of the two stated inputs remain separated for $\delta<1/8$.

The string labels here are genuine flux multiplicities which survive as internal meson modes. The engineered Hamiltonian protects them. Generic plaquette mixing, continuum production rates, the preparation of a jet string and identification of a collider analyzer all lie outside the result.
