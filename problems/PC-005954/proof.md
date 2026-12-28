# Conditional index matching and an isospectral fifth-harmonic control

Monolayer Na₃Bi in the cited study is time-reversal invariant with spin Chern number −1 and zero total Chern number. Charge matching alone therefore cannot obstruct the relevant spin-index switch. No matched pair with an independently specified spin-orbit strength has been constructed.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10001#issuecomment-8116690830) points to [Niu et al.](https://arxiv.org/abs/1701.07301) for the monolayer symmetry and index.

[Neufeld et al.](https://doi.org/10.1103/PhysRevX.13.031011) compare physical SOC-on and SOC-off protocols. I ask whether imposing the proposed additional matches on an alternative pair of Hamiltonians defines a fraction of that contrast. There are two distinct problems with such a prescription.

## 1. Exact exterior matching can forbid the intervention

For an insulating analytic Bloch Hamiltonian (including any finite-range tight-binding model) with an isolated occupied manifold the Riesz projector $P(k)$ is real analytic, by locally integrating the resolvent on a contour separating occupied and empty spectra. No global smooth frame is needed. Consequently the charge curvature
$$
 F=i\,\operatorname{tr} P[\partial_x P,\partial_y P]
$$
is a globally defined real analytic periodic function. If the charge curvature of two such endpoints agrees on **any nonempty open patch** outside the inversion, it agrees on the connected torus by analytic continuation. Integration gives identical first Chern numbers. The path between the endpoints can close its gap without changing this argument about the endpoints themselves.

Thus exact matching of that kind cannot change a total anomalous Hall Chern index. Degeneracies within the occupied group do not help. Matching each resolved band is at least as strong if it implies the trace condition. A finite mesh, tolerances or smooth but nonanalytic modifications are different specifications. For a time-reversal invariant spin Hall insulator equality of the charge curvatures does *not* imply equality of the spin Hall indices. In particular both traces may vanish by inversion and time reversal. With a conserved spin and matching separately within each spin block the obstruction would again apply to the block Chern numbers.

## 2. A residual change can be optical even under a global match

Here is an explicit freedom that survives in a matched comparison. It also tests the further operation of normalizing each harmonic by its angular maximum. Work in the **same fixed orbital basis and with the same position operator** throughout. For an in-plane lattice vector $R$ take the spin-independent two-orbital block
$$
 H_\eta(k)=\delta[\cos\eta\,\sigma_z+
 \sin\eta(\cos(kR)\sigma_x+\sin(kR)\sigma_y)] .
$$
Here $kR$ denotes a dot product. Use one filled valence state per spin, the same two flat eigenvalues $\pm\delta$ in all comparisons and, if needed, an identical spin copy. There is no SOC in this block, $H^*(k)=H(-k)$, both band curvatures vanish identically (one scalar argument), and the block contracts to the atomic limit. Include the whole star of bonds with the point group permuting their orbital labels. Opposite bonds can be exchanged under inversion. Changing $\eta$ changes a physical onsite splitting and an intercell hopping, not the orbital convention. For instance the band metric is $\sin^2\eta\, R_i R_j/4$.

This is optically observable without a weak-drive assumption. Use a fixed finite flat train of an integer number of periods with wave-vector displacement $a u\sin\omega t$, linear polarization $u$. Begin with zero displacement. Over its duration $T$, the density matrix differs in trace norm from its initial value by at most $2\delta T/\hbar$, by integrating the commutator. Inserting the initial valence projector in the current gives, up to a common sign and $e/\hbar$,
$$
 j_\parallel(t)=\delta\sin^2\eta\, (uR)\sin(a\,uR\sin\omega t)
 +O(\delta^2 T |R|/\hbar).
$$
The leading term is independent of $k$, so zone integration cannot average it away. The error bound holds uniformly even at large excursion. For harmonic five the sine coefficient is proportional to
$$
 B_R(u)=\sum_{R'\in{\rm star}}(uR')J_5(a\,uR').
$$
In particular this family changes harmonic radiation with invariant, dispersion, charge curvature and SOC all fixed. For six equally spaced bonds the small-excursion limit after removing common factors is $\sum\cos^6(\theta-j\pi/3)=6(10+\cos6\theta)/32$. At fixed nonzero excursion this leading series alone is insufficient, so consider the following finite-field check.

For stars of arbitrary radius $r$, write $z=ar$. The star sum is a sixfold periodization of $\cos\theta J_5(z\cos\theta)$. It has nonzero Fourier coefficients at all sufficiently large multiples of six for each fixed $z>0$. Indeed the coefficient at even order $m\ge6$ first occurs in the term of degree $m$ in the Bessel series at $l=(m-6)/2$. The absolute ratio of successive contributions at degrees $m+2j$ and $m+2j+2$ is
$$
 \frac{z^2}{16}\frac{(m+2j+2)(m+2j+1)}
 {(l+j+1)(l+j+6)(j+1)(m+j+1)} .
$$
This is uniformly $O_z(1/m)$, so the leading term dominates. Two stars of different radii (e.g. $R$ and $2R$ along the same axis) cannot have proportional angular functions, since their large-order coefficient ratio grows or decays exponentially. Neither can their squared functions be proportional by analyticity. This argument allows both specified nonzero field strengths; no adjustment of the laser to weak intensity is required. For sufficiently small positive $\delta$ the exact normalized yields stay distinct by continuity, since the normalized limiting curves differ at some angle.

## 3. Consequence for attribution

Given any feasible pair with different indices, take the direct sum **at both endpoints** with the same finite multiplicities of both stars. The added spectrum is identical between endpoints, each star is topologically trivial, and the original inversion and SOC are unaffected. Choose $\delta$ in the common gap around the Fermi energy. First activate the shorter star at both endpoints ($\eta=\pi/2$) and turn off the other. With many copies the two normalized fifth harmonics become arbitrarily close, since the currents add coherently and the finite original current is bounded. Now keep the first endpoint and activate only the longer star at the second endpoint. The normalized contrast approaches a nonzero curve. Large *finite* multiplicities suffice to distinguish the comparisons. This uses the same Hilbert space in both experiments. It exhibits residual sensitivity of exactly the observable in question to data the match leaves free.

The construction is conditional on feasibility of the original matched endpoints. It does not insert orbitals into real BiH or measure the fraction of its signal. Restricting to a particular material subspace and a specified microscopic control could define a protocol-dependent number. To report it one would need the control, a norm and tolerance on any approximate match, the optical matrix elements in a common embedding and a pulse prescription. The SOC-on/off contrasts of about 40% and 20% do not supply this information. The separate [black phosphorus control](https://doi.org/10.1103/PhysRevA.109.043102) does not fix it either. In particular failure of attribution does not establish zero topological sensitivity.
