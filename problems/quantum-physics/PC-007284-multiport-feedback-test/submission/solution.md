# PC-7284 · Finite multiport feedback synthesis by observable words, with a common MF and CF plant

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Decoupling criteria and feedback realizability in nonlinear Markovian quantum systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-007284/)

**Partial result**

For fixed finite feedback architectures I test output evasion by operator words, statistical QND visibility by output characteristic functions, and logical protection on a projection by interaction-picture commutants. The same open plant admits a measured variable and a protected qubit under both designs. These are finite-dimensional existential tests. They do not cover arbitrary causal control or nonlinear oscillators.

The hardware and input-output conventions are fixed in the paper. MF is ideal instantaneous current feedback, CF uses finite cascaded field contacts with scalar passive scattering. No universality over controller architectures or claim for unbounded oscillators.

## Model and conventions

Specify finitely many ideal homodyne ports in a fixed passive basis. MF applies Hamiltonian increments $F_j\,dY_j$ directly after each measured output increment. Gains are self-adjoint in prescribed real spans, zero on unused ports. Allow a prescribed static control span, possibly zero. Use the causal unitary dilation of current feedback, with readouts the commuting measured quadratures. For strict invisibility include all outgoing fields of that dilation. CF uses specified chains of field contacts through a controller of fixed dimension with Hamiltonian and couplings in given spans. A chain can run from a plant contact through the controller back to another plant contact. Unconnected plant contacts in the open comparison have independent inputs. Passive scalar scattering can be absorbed in the port bases, tracking the external directions. One can take the union of the resulting tests over finite sizes if no size is prescribed.

Write $(K,M)$ for the resulting Hamiltonian and coupling list, including unobserved noise. MF gives
$$
 M_j=L_j-iF_j,\qquad K=H+H_c+\tfrac12\sum_j(F_jL_j+L_j^\dagger F_j).
$$
In particular the measured real output still has signal $L_j+L_j^\dagger$. For CF on the joint space add all free Hamiltonians once. Along each wire sum the couplings and add $\operatorname{Im}(B^\dagger A)$ to $K$ for each earlier contact $A$ and later $B$, with $\operatorname{Im}D=(D-D^\dagger)/(2i)$. These rules follow by multiplying the infinitesimal unitaries in time order and using $dA_i dA_j^\dagger=\delta_{ij}dt$. For MF the later coupling is $-iF_j$ driven by the real output. Only the measured record and system need be retained operationally.

### Closed tests

Use operator input-output independence for all initial states. For a measured quadrature $h$ write $C=\sum(\bar h_j M_j+h_j M_j^\dagger)$. Evasion means invariance under every c-number displacement $dA\mapsto dA+g f(t)dt$ with $f$ real, equivalently commutation with all Weyl translations in that direction. Demand a nonscalar signal. Form the invariant span $\mathcal V(C)$ of $C$ under
$$
 \mathcal G X=i[K,X]+\sum_j(M_j^\dagger X M_j-\{M_j^\dagger M_j,X\}/2),\quad
 B_j X=[M_j^\dagger,X],\quad D_j X=[X,M_j].
$$
Use complex spans. Then exact BAE is equivalent to
$$
 \operatorname{Re}h^\dagger g=0,\qquad
 \left(\sum_j g_j B_j+\bar g_j D_j\right)\mathcal V(C)=0
$$
where both terms are summed over $j$. The direct term follows by testing the initial increment. After its removal, invariance of every time integral is invariance of the signal flow. Between exponential field vectors, dividing by their overlap, the flow on a constant test interval acts by the matrix exponential of $\mathcal G+\sum_j(v_j B_j+\bar u_j D_j)$ for independent ket and bra amplitudes $v,u$. This follows directly from the quantum stochastic equation. Displacement adds $f$ times the tested combination. Differentiate in successive interval lengths at zero, varying $u,v,f$ independently. Equality requires every word containing a displacement insertion to vanish on $C$, in particular one insertion to the left of each ordinary word. Conversely the rightmost insertion kills the suffix, so all exponential products agree. Exponential vectors are total. No assumption was made about invariance of other readouts.

For a strict QND observable require $X=X^\dagger$ in the commutant of $K,M_j,M_j^\dagger$. A field-independent orbit has zero noise coefficients, hence moves by Hamiltonian conjugation alone. Pairwise commutation puts the continuous finite-spectrum orbit in one diagonal basis and makes it constant.

**One visibility convention.** Use the joint laws of the specified commuting homodyne outputs under vacuum input, starting in normalized spectral blocks of $X$. Visibility means at least one pair of those preparations gives different laws. Include the controller in the normalized blocks for a plant observable tensored with identity, or tensor the plant preparations with a fixed specified controller state instead. For output $r$ in a basis of measured real ports set $H_r(Y)=M_r^\dagger Y+Y M_r$. Form the span $\mathcal W$ from identity by $\mathcal G$ and all $H_r$. Two preparations $\rho,\rho'$ are distinguished iff
$$
 \operatorname{Tr}[(\rho-\rho')Y]\ne0\quad\text{for some }Y\in\mathcal W .
$$
Indeed for a real piecewise constant test vector $s$ the characteristic function of the integrated current is the initial expectation of ordered exponentials acting on identity with generator $\mathcal G+i\sum_r s_r H_r-|s|^2 I_{\rm map}/2$. The last term is the vacuum Itô correction. The cross terms of the current exponential with the system give $M_r^\dagger Y+Y M_r$ by the product rule. On one infinitesimal step this is equivalently the dual instrument integrated against the classical Gaussian characteristic function. Multiply steps using the independent vacuum increments. Differentiating successively in the separate interval lengths and taking polynomial coefficients of the independently variable $s$ generates every such word, and invariance gives the converse. This detects visibility in correlations. For $K=Z\oplus0,M=X_{\rm Pauli}\oplus0$, the two blocks have equal mean signals but $H_1^2(I)=4I_2\oplus0$ separates them.

**Projected logical algebras.** Use matrix units $E_{ab}$ of size $r\ge2$ with $\sum_a E_{aa}=P$ a nonzero projection, not necessarily identity. For strict input independence of the represented observables on the full space test
$$
 [M_j,(\operatorname{ad}_K)^k E_{ab}]=[M_j^\dagger,(\operatorname{ad}_K)^k E_{ab}]=0,\qquad 0\le k<D^2 .
$$
Cayley–Hamilton extends these identities to all orders. Equivalently the interaction-picture couplings and their adjoints commute with every initial matrix unit. They therefore reduce $P$ and act on its range as identity on the logical factor times operators on the multiplicity space. The interaction-picture unitary has the same form there, so full field outputs cannot distinguish logical changes holding the gauge marginal fixed. Returning to the free picture gives the deterministic Heisenberg orbit $e^{iKt}E_{ab}e^{-iKt}$, since the displayed equations also put that entire orbit in the coupling commutant. Conversely a field-independent orbit forces zero noise coefficients and pure Hamiltonian evolution, yielding every displayed derivative. For an autonomous logical algebra add closure under $\operatorname{ad}_K$. This includes $K=0,M=\operatorname{diag}(0,0,1)$ with the upper two-dimensional corner. A weaker requirement on states initially supported in a code, allowing dissipative inflow from outside that changes the extended observables, is not the operator-independence convention used here. For plant-only witnesses tensor the matrix units or QND variable with controller identity.

All three tests are finite polynomial feasibility conditions. Ordinary words through length $D^2$ suffice by stabilization. Matrix unit, spectral projection, orthogonality, nonscalarity and gain constraints are real polynomial equalities or inequalities after separating components. Apply the test first without controllers and negate it, then existentially quantify controller entries and witnesses for the chosen architecture. This characterizes creation by real elimination, including rank-deficient or constrained gains, without promising efficient elimination. For CF require plant dependence of the signal if desired by excluding $I_S\otimes C_c$.

### One plant, both controllers

Let $Z$ be Pauli Z on a gauge qubit, and take the list $P_j=X_g,X_l,Z_l$ on gauge and logical qubits. For each $j$ provide two contacts
$$
 A_j=Z+iP_j,\qquad B'_j=-iP_j,\qquad H=-\tfrac12\sum_j\{Z,P_j\}.
$$
Open noise has trivial commutant. The real first probe measures $2Z$ and fails evasion against a real displacement of the first **return** port $B'_1$ since its displacement derivation on $Z$ is nonzero. For the coherent wiring compare instead the real displacement of the first **probe** input, with a measured output on the second probe wire. This also fails in the open plant by the $iX_g$ term. Use this latter pair for both designs.

MF with gains $P_j,-P_j$ on each pair leaves couplings $Z,0$ and cancels $H$. For CF wire each $A_j$ through an auxiliary contact $iR_j$ to $B'_j$, where $R_j$ are nonzero Hermitian controller operators, for example Pauli matrices on one qubit. The total couplings are $Z+iR_j$. The ordered corrections are $-\!ZR_j$ plus $\{Z,P_j\}/2$ since the mixed $R_jP_j$ products are Hermitian. Hence $K=H_c-\sum ZR_j$. In either loop $Z$ is conserved and measured, the full logical matrix algebra is untouched, and the second real record is its input plus $2Z\,dt$ in differential form. Displacing the first probe therefore leaves it unchanged. This tests a responsive extra record under direct current actuation. Strictly delayed input modulation is a different control problem.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007284/)

- [Yamamoto, linear benchmark](https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevX.4.041029/fulltext)
- [Ticozzi and Viola, subsystem control](https://arxiv.org/abs/0705.1372)
- [Finite-level structural conditions](https://borowiecki.dev/pdf/2610.30616)
- [Linear feedback realization](https://arxiv.org/abs/2604.24243)

## Prior work on this problem

[#7461](https://github.com/OpenRSI-Foundation/physics-commons/issues/7461) includes single-port direct feedback and several coherent architectures. I give a constrained multiport synthesis test, a necessary coherent evasion test and a joint example with the very same open plant. The single-channel qualification raised in [#10778](https://github.com/OpenRSI-Foundation/physics-commons/issues/10778) is respected. In particular Theorem 5(2) of #7461 already creates QND and BAE through controller-free two-port wiring. The added results are multiport synthesis under gain restrictions, the statistical and projected-algebra tests and simultaneous logical protection on the common example.
