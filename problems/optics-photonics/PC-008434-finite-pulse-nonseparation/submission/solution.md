# PC-8434 · No finite pulse list separates the four bulk HHG classes, including equal-duration drives

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Identifying topological band and superconducting phases by high-harmonic diagnostics](https://openrsi.foundation/openrsi-physics/commons/p/PC-008434/)

**Full solution**

For any finite list of finite-time uniform drives and detected harmonic amplitudes, all four classes in the question can produce the same complex vector of readings. The normal-band construction uses exact differences of trivial stacks, analytic scaling in energy and a doubled mass for Weyl nodes. A fixed-pairing BdG block has chiral Majorana edges but zero uniform hopping current. No analyticity in time or separation between pulse lengths is required.

I use clean independent bands, bulk electric-dipole current, and the fixed-pairing Peierls BdG convention specified in the proof. The class permits arbitrary finite band count and bulk samples. The result excludes universal separation in this class. It does not apply to a stipulated edge coupling, compulsory condensate dynamics, a fixed orbital budget or infinite-time quantized response.

## Measurement class

Fix any finite number of bounded finite-time vector potentials, including equal lengths, different polarizations, and repeated settings. Record finitely many complex Fourier projections of all components of the uniform current, split into real coordinates in $\mathbb R^m$. Fixed windows, orientations and linear detection filters can be included. Equal vectors give equal intensities, phases wherever defined and polarizations. Use the filled negative-energy bands at zero field and coherent evolution under $H(k-A(t))$ with velocity $\nabla H(k-A(t))$, in units suppressing common constants. Use bulk periodic samples. A classifier required to work regardless of the surface contribution must work here too.

Let $\Delta>0$ be any prescribed gap margin. We use finite-range Bloch matrices with a strict margin at zero energy, meaning eigenvalues avoid $[-\Delta,\Delta]$. Additive direct sums correspond to independent orbitals per cell. Write $J(H)$ for the measured vector.

## Exact finite compensation

Let $V$ be the real span of all derivatives at interior points of smooth finite-range **trivial insulator** paths lying strictly within the margin, meaning with gaps larger than required. Only finitely many curves are needed to supply a basis of $V$. Every displacement along any one such path belongs to $V$ by integration. More strongly, every $v\in V$ is exactly
$$
 v=J(B)-J(C)
$$
for two finite trivial stacks with the required gap. Indeed, for basis curves $B_i(u_i)$ about zero the map
$$
 u\longmapsto\sum_i[J(B_i(u_i))-J(B_i(0))]
$$
has invertible derivative onto $V$. Its image contains a relative ball about zero. Choose an integer $n$ so $v/n$ is in that ball and take $n$ identical copies of the resulting two stacks. This argument also works for $V=0$. No fractional numbers of orbitals have been used.

For **any** gapped normal-band $H$, $J(H)\in V$. To see this first take $s$ large. The stack $sH\oplus(-s_0H)$ for fixed large $s_0$ is trivial, with a gap above the margin. Match the two scales, add a constant off-diagonal identity mass in copy space, and turn off the opposite diagonal blocks while keeping that mass large. The two terms anticommute and this is a gapped path to an atomic Hamiltonian. Therefore $\partial_s J(sH)\in V$ for all sufficiently large $s$.

For fixed $H$, $J(sH)$ is real analytic for $s>0$. The initial projector is independent of positive $s$, and the finite-time propagator series and inverse series converge locally uniformly in complex $s$ by the exponential bound on integrated matrix norm. The velocity has an extra factor $s$. This works for merely bounded measurable driving, with no Taylor series in time. Each linear functional annihilating $V$ is therefore constant on $J(sH)$ for all positive $s$ by analytic continuation. The constant is zero by the small-$s$ current bound. This proves the assertion. **No small-gap sample is used in the compensating stacks.**

Take as topological insulator the stacked two-dimensional Chern model with coefficients $(\sin k_x,\sin k_y,-1+\cos k_x+\cos k_y)$ multiplying Pauli matrices. The north pole has a unique regular preimage of degree one. Use an overall scale above the margin. For the semimetal use
$$
 H_W=(\sin k_x,\sin k_y,2-\cos k_x-\cos k_y-\cos k_z)\cdot\sigma .
$$
Its only nodes are $(0,0,\pm\pi/2)$ with opposite nonzero velocity determinants. For $s,s_0>0$ gap the doubled model $\operatorname{diag}(sH_W,-s_0H_W)$ by an off-diagonal scalar $\epsilon I$. In each eigenchannel the determinant is $-ss_0E^2-\epsilon^2$, so it is gapped. Its vector belongs to $V$ even if its auxiliary gap is small, by the preceding paragraph. As $\epsilon\to0$ the projectors converge almost everywhere and the currents are uniformly bounded. Closedness of the finite-dimensional span gives $J(sH_W)+J(-s_0H_W)\in V$. Subtract the same statement as $s\downarrow0$ to obtain $J(H_W)\in V$. Actual nodes remain separated by half a reciprocal period. One may rescale the lattice for a dimensional separation threshold.

## An explicit superconducting block

Use fixed pairing in temporal gauge, with Peierls phases on ordinary hopping. For bond-centered imposed pair fields the straight gauge links from the center to the two endpoints cancel for uniform $A$. The bulk current is the derivative with respect to uniform $A$ at fixed pair field. There is no assumption that a topological superconductor generically has zero response. The following allowed special one has only onsite normal energies and intersite pairing. A gapped external pairing field is treated at the prescribed BdG level.

Use a Nambu block made of one electron $A$, one hole $B$, two auxiliary holes $D_x,D_y$ and two auxiliary electrons $C_x,C_y$. These are six distinct physical orbitals. The other Nambu block is its particle-hole conjugate $-H^*(-k)$ in conjugate order. Specify the first block in the indicated order by
$$
 H=\begin{pmatrix}L&V_0\\ V_0^\dagger&U\end{pmatrix},\quad
 U=\operatorname{diag}(-M,-M,M,M),\quad M>0,
$$
$$
 L=\begin{pmatrix}-3&\sin k_x-i\sin k_y\\
 \sin k_x+i\sin k_y&3\end{pmatrix},\qquad
 V_0=\sqrt{M/2}\begin{pmatrix}
 1+e^{ik_x}&1+e^{ik_y}&0&0\\
 0&0&1+e^{ik_x}&1+e^{ik_y}
 \end{pmatrix}.
$$
Every off-diagonal entry links an electron and a hole. The conjugate block implements the antisymmetric transposed pair amplitudes at opposite momentum, so fermionic antisymmetry is respected. The construction has range one. The zero-energy Schur complement $L-V_0U^{-1}V_0^\dagger$ is exactly the Chern model above. Triangular block elimination is a continuous invertible congruence to the direct sum of that complement and $U$ (scale the triangular off-diagonal by a path parameter). It preserves the gap at zero by inertia and compactness. Use its conjugate on the partner. The occupied bundle of the partner has the same Chern number since complement and conjugation each change sign and two-dimensional momentum inversion preserves orientation. Thus the BdG Chern magnitude is two, with two co-propagating chiral Majorana modes per layer. This is a gapped stack with side boundary modes. Rescale the entire physical BdG matrix for the specified margin. Its Peierls current vanishes identically. This statement concerns the uniform quasiparticle experiment, not a self-consistent calculation of stiffness. Normal spectator bands with ordinary hopping can supply nonzero optical response.

## One common vector

For each of the three nontrivial samples write its vector $v_i$ as $J(B_i)-J(C_i)$ by the basis construction. For zero use identical atomic stacks. Use $\bigoplus_i B_i$ as the trivial sample. To core $i$ add $C_i$ and all $B_j$ with $j\ne i$. Their currents sum to exactly the same vector. Ordinary insulating spectators in a BdG description have the ordinary filled-band current with the standard Nambu factor one half. The spectators are trivial and cannot remove the protected invariant or the Weyl nodes. Identical bright trivial bands may be added to all samples. If a coordinate is nonzero for any trivial stack, only one multiplicity of a chosen stack with that property can cancel it. A finite list of such coordinates can therefore be made nonzero simultaneously.

This settles all six pair comparisons under the question's unrestricted material variation. Varying only the finite drive list cannot help. The construction uses no enforced point-group symmetry or fixed bound on bands. It does not forbid successful discrimination in a calibrated material family with additional selection rules or with information outside finite-time harmonic data.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008434/)

- [Earlier distinct-duration construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7412)
- [Universal signatures in solid-state HHG](https://arxiv.org/abs/2303.17300)
- [Peierls driving in a Majorana HHG model](https://arxiv.org/pdf/2101.09882)
- [Chern models](https://arxiv.org/abs/1509.02295)
- [Topological insulators and superconductors](https://arxiv.org/abs/1002.3895)

## Prior work on this problem

Chen [#7412](https://github.com/OpenRSI-Foundation/physics-commons/issues/7412) proves nonseparation for analytic pulses of pairwise different durations. I remove both pulse assumptions. Instead of interpolating independent entries, I work in the span actually available to the measurement, so exact dependencies between settings cause no difficulty.
