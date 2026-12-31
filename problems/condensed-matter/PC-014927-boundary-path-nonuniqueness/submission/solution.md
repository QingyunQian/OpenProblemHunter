# PC-14927 · Identical condensate data admit different orders and different critical spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Direct continuous transitions and universality classes for SymTFT-constructed anyon proliferation transitions](https://openrsi.foundation/openrsi-physics/commons/p/PC-014927/)

**Partial result**

There is no single-valued decision from $(\mathcal T,A)$. With the same two gauged Ising fields and the same endpoints, quadratic paths give either one continuous transition or two with an intermediate toric code. A local controller gives an exact first-order path and also works for the doubled-Fibonacci diagonal condensate. Even a specified computable boundary path admits no general decision algorithm in the precision-oracle model.

The negative result concerns the requested general decision and assignment of a fixed point. It uses the single gauged Ising transition given in the question. The first-order construction is a different boundary action from the bare Fibonacci string-tension or a particular Chern–Simons–Higgs trajectory. It makes no prediction for those fixed dynamics. The computability statement explicitly specifies its input model. No general classification of specified strongly coupled actions is claimed.

## 1. A negative answer with the input specified

A pair $(\mathcal T,A)$ plus the symmetry-boundary construction does **not** assign a transition order, a critical theory or exponents. In fact fixing the matter representations, both microscopic endpoint Hamiltonians, the number of tuning parameters and the polynomial degree of the interpolation still leaves a choice between one continuous transition and a split transition. I give the example and its entire decision diagram. I then give a separate exact first-order construction, including a nontannakian example. Finally I consider specifying the action by numerical access to the couplings.

The distinction is between the topological data of the slab in [1] and the choice of a trajectory in its space of boundary actions. The possibility of several mass parameters and of splitting is already present in [2]. The argument here uses fixed endpoints to show nonuniqueness, and gives an algorithmic obstruction even with additional dynamical data.

## 2. Same fields, same endpoints, different number of transitions

Take two toric codes, with electric charges $e_1,e_2$. Put
$$
 \mathcal T=D(\mathbb Z_2)\boxtimes D(\mathbb Z_2),
 \qquad A=(1\oplus e_1)\boxtimes(1\oplus e_2).
$$
This is the regular electric algebra. Its dimension is four, its constituents are mutually local, and after identifying them with vacuum all remaining magnetic charges are confined. Hence $\mathcal T/A$ is trivial.

Use the product of two copies of the single gauged Ising boundary transition specified as known in the question. The charged scalars transform by the two independent sign characters. No coupling mixes the copies. In particular this is a fixed restricted family of the boundary actions in [1]. Write $u$ for a tuning coordinate increasing from disordered to ordered. Let $u_c\in(0,1)$ be the unique continuous Ising crossing of one copy. No numerical knowledge of $u_c$ is needed. A concrete realization on the plane in unitary gauge has one qubit on each link and
$$
 h(u)=K\sum_p (1-B_p)/2+(1-u)\sum_v(1-A_v)/2
     +u\sum_\ell (1-Z_\ell)/2 .
$$
Here $A_v$ is the star of $X$ and $B_p$ the flux of $Z$. Keep flat gauge fields at low energy. Equivalently impose flatness, or retain the positive flux cost $K>0$. In a fixed flux sector write $Z_{vw}=\eta_{vw}\sigma_v^z\sigma_w^z$ with the required reference signs and $A_v=\sigma_v^x$, projecting onto the even global flip. The ferromagnetic unfrustrated sector minimizes the spin ground energy. In the $\sigma^x$ basis replacing components by absolute values can only lower the quadratic form when all signs are chosen positive. Fluxes therefore cost at least their explicit penalty. The electric correlation string telescopes to two spin operators. This is the familiar gauged Ising transition, used here as input rather than a proposed solution for unknown Ising data.

For $s\in[0,1]$ choose exactly one path parameter and one fixed design coefficient $0\le\delta\le1/2$. Set
$$
 H_\delta(s)=h_1(s)+h_2(s+\delta s(1-s)).
$$
The two endpoint operators are independent of $\delta$, and the second argument has slope at least $1/2$ everywhere.

* For $\delta=0$ there is a single continuous transition. The infrared fixed point is the tensor product of two independently gauged Ising fixed points. This coincidence can be protected by interchange of the two copies or simply tuned. It need not be stable to perturbations outside this family.
* For $\delta>0$ the second copy condenses at the unique $s_2$ with $s_2+\delta s_2(1-s_2)=u_c$. Then $0<s_2<u_c$. The interval $(s_2,u_c)$ has precisely the first toric code as its topological order. At $u_c$ the remaining charge condenses. The first crossing is a gauged Ising transition with a gapped toric-code factor, the second a gauged Ising transition with a trivial gapped factor. The width is exactly $\delta s_2(1-s_2)$.

Two different nonzero design coefficients in the two copies, taken equal or unequal, give the same distinction if one wants strictly quadratic interpolation in both copies. The result is unchanged by a common monotone reparametrization.

In the direct case the scaling spectra tensor, so dimensions add, with gauge projection separately in each factor. The single thermal exponents in the split case and the simultaneous thermal exponent on the diagonal are $\nu=1/(3-\Delta_\epsilon)$, $z=1$. The electric string endpoints in each critical copy have two-point exponent $2\Delta_\sigma$, while the local thermal field has two-point exponent $2\Delta_\epsilon$. With [3] these give approximately $0.630$, $1.036$ and $2.825$ for $\nu$ and the two respective correlation exponents. These are physical estimates. Neither charged spin by itself is a local order parameter.

## 3. Even the direct continuous fixed point is not selected

One can keep a neutral boundary scalar in the field list in both versions. For a precise example use a decoupled ordinary transverse-field Ising copy, with parameter $u$ increasing towards order. Let $s_c$ be the charged simultaneous crossing and $v_c$ the critical parameter for the neutral copy. Take an interval in the disordered side near $v_c$. In one action choose
$$
 v(s)=v_c-b(s-s_c)^2
$$
with $b>0$ small, and in the other choose $v(s)-b' s(1-s)$ with $b'>0$ small. These are identical at the two endpoints. In the latter case the neutral sector stays massive. In the former it is disordered on both sides and critical exactly at $s_c$. No intermediate phase appears and the transition remains continuous, but there is a third Ising factor, this time ungauged, with a **local** spin field of dimension $\Delta_\sigma$. Its correlation length varies as $|s-s_c|^{-2\nu}$ on this path. The factor of two is the tangency of the scaling field, not a new intrinsic thermal eigenvalue. Thus the complete fixed point and even the list of local critical exponents require dynamical information. This example is deliberately tuned, as is permitted by the question.

## 4. Exact first-order paths

The following local construction works whenever the two boundary endpoints admit positive frustration-free local terms after matching the microscopic Hilbert spaces by trivial ancillas. Keep any common positive constraints in $H_{\rm com}$. Write the remaining endpoint terms as $h_{j,0}, h_{j,1}$, padding by zeros. Group terms on bounded supports and choose a nearby controller site $j$ per group on a connected lattice. At the symmetry boundary put neutral two-state variables $z_j=\pm1$ commuting with the matter. Define
$$
 H(t)=H_{\rm com}+\sum_j
 \left(\frac{1-z_j}{2}h_{j,0}+\frac{1+z_j}{2}h_{j,1}\right)
 +J\sum_{j\sim k}\frac{1-z_j z_k}{2}-t\sum_jz_j,\qquad J>0 .
$$
All changes are local. The field multiplies boundary energy densities and selects which terms govern the charged matter. It is a dynamical degree of freedom with a domain-wall cost, not a choice of bulk.

For $V$ controller sites the ground energy is exactly $-V|t|$. Positivity gives the lower bound and a uniform controller with the endpoint ground state attains it. For $t\ne0$ every wrong spin costs at least $2|t|$ and in the favored uniform sector the endpoint gap applies. At $t=0$ any nonuniform configuration costs at least $J$. The two uniform phases coexist and the one-sided derivatives of the energy density are opposite. This proves a first-order jump without using a semiclassical potential. It applies in particular to the two charged fields of §2 with the flat constraints retained and endpoint terms taken from $u=0,1$.

There is also a genuinely modular example of the same mechanism. Use the doubled Fibonacci string-net realization in [2,4]. Its diagonal algebra is $1\oplus(\tau,\bar\tau)$ of dimension $1+\varphi^2$, where $\varphi=(1+\sqrt5)/2$. Its nontrivial summand has noninteger dimension. Squaring the summand generates both individual Fibonacci objects, so the generated subcategory is the entire modular category. Keep the vertex branching constraints fixed. At one endpoint use the positive plaquette terms $1-B_p$ and at the other use the positive edge tensions $1-L_\ell$ pinning the vacuum label. Both are frustration free. The first is doubled Fibonacci and the second has the unique empty string net and an integer gap. The canonical diagonal condensate gives precisely this termination. Indeed the only nontrivial twist-one simple is $(\tau,\bar\tau)$, and the Lagrangian dimension requires its multiplicity one. Neutral control of the boundary plaquette and tension coefficients as above produces an explicit direct first-order realization. This example modifies the dynamics. It does not decide the order of the unmodified string-tension Hamiltonian or of a particular proposed Chern–Simons–Higgs flow.

## 5. What if the boundary action is supplied numerically?

There is a further distinction between a symbolic criterion and a uniform algorithm. Suppose every real coefficient of the polynomial boundary path is supplied by an algorithm returning rational approximations within $2^{-m}$ on input $m$. No algorithm can always decide the requested dichotomy, even on the charged family of §2. For a machine $P$ on a fixed input take
$$
 \delta_P=
 \begin{cases}
 2^{-T-2}&\text{if it halts after }T\text{ steps},\\
 0&\text{if it never halts}.
 \end{cases}
$$
Simulating $m$ steps suffices to produce the required approximation, using zero when no halt was seen. All coefficients of the two quadratic paths are thus uniformly computable. One direct continuous crossing is equivalent to nonhalting by §2. A total decision procedure would solve the halting problem. This argument uses the representation of numbers explicitly stated here. It makes no undecidability claim for exact rational coefficient lists, and a promised positive separation of the crossing times would materially change the test.

Consequently neither transition order nor a unique set of critical data can be assigned to the supplied topological input. A specified flow with further dynamical promises is a different problem.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014927/)

[1] [Proliferation Transitions for Non-Abelian Anyons](https://arxiv.org/abs/2608.12303) and [The SymTFT and Quantum Phases of Matter](https://arxiv.org/abs/2611.21715). The symmetry boundary bears the matter dynamics while the slab bulk and physical face stay fixed.

[2] [Field theories and critical excitations at anyon condensation transitions](https://arxiv.org/abs/2610.28148), especially the split mass discussion in §II and doubled-Fibonacci string tension example. [Self-dual Higgs transitions](https://arxiv.org/abs/2601.20945) and [the statement discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/7671) describe a distinct dynamical question.

[3] Kos, Poland, Simmons-Duffin and Vichi, [Precision Islands in the Ising and O(N) Models](https://arxiv.org/abs/1603.04436) for illustrative estimates of the three-dimensional Ising dimensions. No numerical exponent is used to locate a crossing.

[4] Levin and Wen, [String-net condensation](https://arxiv.org/abs/cond-mat/0404617), for the commuting-projector endpoints.
