# A material reference in linearized gravity

This is a sufficient model for the assumptions of [the finite test](proof.md). It specifies the reference matter, solves the constrained interaction including that matter, and explains what happens to the logical identity when the reference has distinguishing gravitational moments. The four-level code is idealized. An arbitrary auxiliary device need not have these properties.

## 1. Specify matter before solving for the gravitational interaction

Take two distinguishable massive particles in pairs of traps, and a third, **gravitating** trapped particle as a reference carrier. Its position, momentum and the trap belong to the apparatus. Only an internal four-state label of the third particle is $`R`$. During propagation use four equal-mass complex fields $`\psi_\alpha`$ in the one-particle nonrelativistic sector, with the common minimally coupled action (units $`c=\hbar=1`$ in this section)

```math
S_{\rm car}=-\int d^4x\sqrt{-g}\sum_{\alpha=1}^4
 \left[g^{\mu\nu}\partial_\mu\psi_\alpha^*\partial_\nu\psi_\alpha+
 (M^2+V)\psi_\alpha^*\psi_\alpha\right].
```

Here $`V`$ stands for a flavor-independent scalar trap interaction with apparatus degrees of freedom. Include its sources and the forces holding the paths in the total action so the flat-space total stress is conserved on the unperturbed motion. During the interaction the other matter is a flavor singlet. Choose the same orbital wave function and controls for all four labels and no label-changing or label-dependent nongravitational interactions. Coherent preparation and readout can break this symmetry **outside** the propagation interval. Assume no superselection rule forbids using the four labels coherently.

With signature $`(-+++)`$ set $`g=\eta+h`$. The first variation is $`\tfrac12\int h_{\mu\nu} T^{\mu\nu}d^4x`$. For instance the carrier kinetic term contributes the sum over $`\alpha`$ of

```math
\partial_\mu\psi_\alpha^*\partial_\nu\psi_\alpha+
 \partial_\nu\psi_\alpha^*\partial_\mu\psi_\alpha-
 \eta_{\mu\nu}\big[\partial^\lambda\psi_\alpha^*\partial_\lambda\psi_\alpha+
 (M^2+V)|\psi_\alpha|^2\big]
```

to $`T_{\mu\nu}`$ with the interaction assigned here to the carrier. The common action and its metric derivative commute with all internal $`U(4)`$ rotations. In one-particle matrix elements the internal contraction is $`\delta_{\alpha\beta}`$ times the same orbital kernel, including for spatial stresses and momentum density. Equivalently on a fundamental representation with orbital multiplicity, every invariant operator is an operator on the multiplicities times the identity on the four labels. This follows by commuting first with all independent phases and then with label permutations. It assumes a symmetry-preserving truncation, and no additional flavor-carrying matter that exchanges the carrier's label with another subsystem. Internal symmetry as a way of hiding information from gravitational probes is a known idea, see [Donnelly and Giddings, p. 3](https://arxiv.org/pdf/1805.11095). Here it is only a symmetry of the retained matter theory during the experiment.

## 2. Include the carrier in the field equation

The harmonic-gauge linearized equations are

```math
\partial^\mu\bar h_{\mu\nu}=0,\qquad
 \Box\bar h_{\mu\nu}=-16\pi G_{\rm N} T_{\mu\nu},\qquad
 \bar h_{\mu\nu}=h_{\mu\nu}-\tfrac12\eta_{\mu\nu}h^\lambda{}_\lambda.
```

At lowest order in velocities and in the near zone the sourced part has $`\bar h_{00}=-4U`$, $`h_{00}=-2U`$, $`\nabla^2 U=4\pi G_{\rm N}\mu`$ with $`\mu=T_{00}`$ to this order. The total mass density includes both path masses, the carrier and other massive apparatus. In the path-diagonal narrow-packet limit, on path $`i=(i_1,i_2)`$ it takes the explicit form

```math
\mu_i(x)=m_1 g_1(x-r_{1i_1})+m_2 g_2(x-r_{2i_2})
       +M g_3(x-\widehat Q)+\mu_{\rm app}(x).
```

All terms act identically on the internal label. Here $`g_j`$ are normalized finite profiles, $`\widehat Q`$ is the **orbital operator** of the carrier, and the indicated equal-time position densities commute. Profiles can be retained to avoid self-energy singularities.

Eliminating $`U`$ with decay at infinity gives $`U(x)=-G_{\rm N}\int\mu(y)d^3y/|x-y|`$. In the Newtonian action the terms $`-\int [|\nabla U|^2/(8\pi G_{\rm N})+U\mu]\,d^3x`$ reduce to $`-\tfrac12\int U\mu\,d^3x`$ by the field equation and integration by parts. Thus the interaction energy is

```math
H_{{\rm N},i}=-\frac{G_{\rm N}}2\int\!\!\int
 \frac{\mu_i(x)\mu_i(y)}{|x-y|}\,d^3x\,d^3y .
```

In particular, away from self terms, the point-particle limit includes

```math
-G_{\rm N}\left[
 \frac{m_1m_2}{|r_{1i_1}-r_{2i_2}|}
 +\frac{m_1M}{|r_{1i_1}-\widehat Q|}
 +\frac{m_2M}{|r_{2i_2}-\widehat Q|}\right].
```

The last two operators can change the carrier's orbit and entangle it with the paths. They cannot distinguish or rotate its logical label. Dropping them could change the channel being calibrated. For the weak-field constraint reduction and the distinct role of radiative degrees of freedom see [the first-principles analysis](https://arxiv.org/abs/2103.08044), in particular Section 6.1.

If linear radiative modes are retained, their transverse-traceless coupling is obtained from the same stress variation. Projecting $`T_{ij}`$ in spatial indices preserves the internal identity. The linear constraint sources, their solutions with common boundary data, and the radiation vertex are all flavor invariant. Thus the symmetry argument also applies to these terms when retained in a regulated joint Hamiltonian. Initial free radiation and homogeneous solutions must have no hidden dependence on the chosen logical preparation. The argument does not factor space into bare local gravitational subsystems. See also [the analysis of subsystem independence in GIE](https://arxiv.org/abs/2512.17024).

## 3. Prepare and decode the logical register

After solving the constraints, take the same initial state $`\sigma_E`$ of orbital, trap and independent field modes on every use, in operational variables. The logical joint input $`\chi_{AR}`$ can be entangled. Equivalently one can use a fixed linear encoding which attaches the constraint solution to each branch and acts identically on each internal label. This allows a path-dependent dressing, provided the preparation and the decoder both implement that same definition of path coherence. Assume confinement to the path code for a trace-preserving four-path readout. More general leakage needs a fixed trace-preserving recovery or an enlarged output.

The preceding calculation gives a generator on paths and remaining modes times $`I_R`$. This conclusion uses the specified stress, even when carrier backreaction is present. For illustration keep fixed paths, so the propagator is branch controlled with operators $`U_i`$ on $`E`$ including all three pair interactions and the common free motion. Write $`\chi=\sum_{ij}|i\rangle\langle j|\otimes\chi_{ij}`$ with arbitrary reference blocks. The actual decoded state is

```math
G(\chi)=\sum_{ij}|i\rangle\langle j|\otimes\chi_{ij}
 \operatorname{Tr}_E(U_i\sigma_E U_j^\dagger).
```

The scalar matrix is positive semidefinite with unit diagonal by the Gram representation using $`U_i\sqrt{\sigma_E}`$. Thus the same channel acts on every reference block. This model realizes all three hypotheses, including the entangled input if the initial encoder can prepare two Bell pairs. For paths with transfer, a common isometry and the same internal identity give the usual Kraus representation by purifying $`\sigma_E`$ and resolving the final environment in a basis. The quantum model assumes a consistent joint quantum evolution. The separate operational derivation in [proof.md](proof.md) avoids that microscopic assumption.

## 4. What fails for an imperfect reference

Exact degeneracy, symmetry of the stresses and common preparation are substantive inputs. Two levels whose energies differ by $`\Delta E`$ gravitate differently. Restoring units, if the potential at a fixed carrier differs by $`\Delta U`$ between branches, a relative phase difference $`\Delta E\int\Delta U\,dt/(\hbar c^2)`$ results up to the sign convention for a phase. A single common reference rotation cannot generally cancel this branch dependence.

There is a useful sharper Newtonian estimate when total mass and dipole match as **operators** on the code. Write $`\delta\mu(x)`$ for the remaining noncommon mass density centered on the carrier, supported in $`|x|\le a`$. Suppose $`\int\delta\mu=0`$, $`\int x_j\delta\mu=0`$ and $`M_2=\int |x|^2\|\delta\mu(x)\|d^3x<\infty`$. For path masses at distances at least $`L>a`$ from the carrier center the direct distinguishing interaction obeys

```math
\|V_{\rm diff}\|\le G_{\rm N}(m_1+m_2) M_2/(L-a)^3.
```

Taylor expand $`1/|r-x|`$ to first order. The Hessian has operator norm $`2/|r-x|^3`$ and the integral remainder has weight $`1/2`$. This gives the stated bound branch by branch. Other interactions and leakage must be budgeted separately. As in the main solution, an interaction norm bound integrated over time and divided by $`\hbar`$ bounds the state-vector deviation, so its square bounds the pure-reference failure when this is the only imperfection. The [operational error law](sharp.md) need not assume this particular imperfection model.

This is a conditional low-energy construction. It derives the logical decoupling for an ideal internal multiplet coupled through linearized gravity. It does not establish the existence of exact global flavor symmetries in ultraviolet gravity or certify any particular laboratory realization.

[gravity.py](gravity.py) is a dimensionless finite test of the reduced three-body formula in Section 2 and the controlled evolution in Section 3. The carrier hops between two positions, and the two masses are on fixed paths. The script checks the three separate interactions against half the total density-potential contraction for each configuration. It verifies all 16 internal matrix-unit commutators and tests the channel on 17 entangled inputs, then deliberately introduces a branch-dependent internal shift. See [output](gravity.txt).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
