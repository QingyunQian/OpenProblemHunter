# PC-7284 · Finite multiport feedback synthesis by observable words, with a common MF and CF plant

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Decoupling criteria and feedback realizability in nonlinear Markovian quantum systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-007284/)

**Full solution**

For specified finite direct homodyne actuators and finite coherent networks I give necessary and sufficient real polynomial tests for creation of each property, with exact BAE against a chosen displaced input even with responsive auxiliary records. One two-qubit plant gains BAE, a plant QND variable and an invisible logical qubit under either controller. No free static Hamiltonian is needed in this example.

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

For a strict QND observable require $X=X^\dagger$ in the commutant of $K,M_j,M_j^\dagger$. Necessity follows because a field-independent orbit has zero noise coefficients, hence moves by Hamiltonian conjugation alone. Its members commute pairwise, so in a common diagonal basis the continuous finite-spectrum orbit is constant. Use direct linear visibility, e.g. require a measured $C$ to distinguish two normalized spectral blocks of $X$ by their traces. If visibility specifically means exact recovery in the span of signal drifts impose $X\in\operatorname{span}_{\mathbb R}(I,C_1,\ldots,C_s)$ instead. The example meets both.

For a full tensor DFS require matrix units $E_{ab}$ of size $r\ge2$, summing on the diagonal to identity, with
$$
 [M_j,(\operatorname{ad}_K)^k E_{ab}]=[M_j^\dagger,(\operatorname{ad}_K)^k E_{ab}]=0,\quad 0\le k<D^2
$$
for total dimension $D$. This tests noise-free evolution of the logical observables. Cayley–Hamilton extends it to all orders. In the interaction picture all field couplings then act on the commutant of the initial algebra, so the full outputs are insensitive to logical changes. Conversely noise independence forces these equations by the same noise-coefficient argument. To require an autonomous logical algebra add closure under $\operatorname{ad}_K$. To restrict either property to the plant impose tensor identity on the controller.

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

[#7461](https://github.com/OpenRSI-Foundation/physics-commons/issues/7461) includes single-port direct feedback and several coherent architectures. I give a constrained multiport synthesis test, a necessary coherent evasion test and a joint example with the very same open plant. The single-channel qualification raised in [#10778](https://github.com/OpenRSI-Foundation/physics-commons/issues/10778) is respected.
