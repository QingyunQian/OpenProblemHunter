# An orbital-response realization of a density-cell memory kernel with an open Maxwell port

Partial result reformulating an independent-particle response. An orbital-free construction of the kernel from the ground-state density alone remains open.

The matrices $`A,C,H`$ in $`K(z)`$ are built from occupied and empty orbitals and their gaps in the reference potential. A two-level example with chosen $`A=H=5,C=1`$ gives a leading small-source linewidth ratio 3:2. No far-field resonance spectrum of a finite metal has been computed from its ground-state density.

## Orbital construction after potential inversion

Use atomic units for the electronic equations and consistently scaled electromagnetic units. A number-density perturbation is $`x`$ with the constant mode removed. On a finite real-space basis with cell-volume factors absorbed take $`B=-\nabla\cdot(n_0\nabla/m)>0`$ with zero normal current on the confining boundary. Keep connected active cells. In the continuum this is the longitudinal mass sum rule. For a finite orbital discretization use the actual double commutator mass matrix as described below.

Recover a reference scalar potential by the noninteracting constrained search (minimize the occupied kinetic trace at density $`n_0`$, taking the density multiplier). Equivalently maximize the sum of occupied eigenenergies minus $`\int v n_0`$ over potentials, since the derivative is the density mismatch. Assume a unique gapped finite-shell solution up to constants, or specify the occupations and reference if degeneracies occur. A finite metal can have a shell spacing. No periodic extension into the optical exterior is required.

For real orbitals and positive occupied-empty gaps $`\Delta_j`$, take columns $`F_j=\sqrt{2\Delta_j}\,\phi_i\phi_a`$ in the density basis, counting spin occupations separately. More generally include the square root of the occupation difference. Put $`D_{jj}=\Delta_j^2`$. Pairing the positive and negative frequency terms gives the reference susceptibility at $`\Im z>0`$,

```math
\chi=F(z^2-D)^{-1}F^T,\qquad B=FF^T.
```

Indeed the first frequency moment for a real test potential $`f`$ is the occupied trace of $`[f,[H,f]]=\vert\nabla f\vert^2/m`$ for a local continuum reference, giving the specified $`B`$. Use the projected moment for both inertia and response if truncating. Drop null rows in the sense of restricting to the range.

## Kernel and sign

Euler plus continuity in a scalar energy perturbation $`v`$ give $`z^2 x=B(v+Kx)`$. Hence $`K=z^2 B^{-1}-\chi^{-1}`$. This includes the full kinetic term. Subtract any instantaneous kinetic Hessian already implemented. To avoid inverting a near-singular response at every frequency, complete the orthonormal rows of $`U=B^{-1/2}F`$ by rows $`V`$. Put $`A=UDU^T`$, $`C=UDV^T`$, $`H=VDV^T`$. Then

```math
K(z)=B^{-1/2}[A+C(z^2-H)^{-1}C^T]B^{-1/2}.
```

This follows by block elimination and defines a real-space matrix on density cells. It is analytic in the upper half plane with nonpositive imaginary part at positive real frequency approached from above, in the distributional sense. Discrete poles need no artificial Lorentzian widths. An electronic continuum can be included by the spectral measure of $`H`$. At zero frequency the positive Schur complement gives a stable restoring force.

## Open field port

For charge $`-e`$ choose polarization shapes $`Sx`$ satisfying $`\nabla\cdot Sx=e x`$, for instance $`Sx=-e(n_0/m)\nabla B^{-1}x`$ for the continuum metric. For projected shapes one may solve the corresponding divergence problem on the cell mesh. Then charge and current are $`-ex,-izSx`$ and the work-conjugate drive is $`v=-S^T E`$ (integration by parts gives $`-e\phi`$ in electrostatics). This specifies the transverse completion used here. Let $`G(z)`$ send polarization to electric field by outgoing Maxwell propagation in vacuum, including the longitudinal field. Include no separate Hartree term. With $`y=B^{-1/2}x`$, $`L=SB^{1/2}`$, solve

```math
\left[\begin{pmatrix}A&C\\C^T&H\end{pmatrix}-z^2 I-
\begin{pmatrix}L^T G(z)L&0\\0&0\end{pmatrix}\right]\binom{y}{h}=\binom{L^T E_{\rm inc}}0.
```

The hidden coordinates eliminate to the stated kernel. The instantaneous mechanical energy of the undriven oscillator block is positive and its power input is $`\int E\cdot\partial_t(Ly)`$, exactly canceled in Poynting balance. Thus radiation has the damping sign. The far-field pattern is proportional to $`k^2(I-\hat r\hat r^T)\widehat{Ly}(k\hat r)`$, $`k=z/c`$. Compute peaks and half-power crossings from its squared norm or continue the matrix to outgoing poles with nonzero incident and observed residues. For isolated narrow poles use $`-2\Im z`$ for the leading full width. Dark poles need not appear.

## Chosen two-level illustration

In one bright cell coordinate and one hidden coordinate take $`A=H=5,C=1`$. This is the projection of equal normalized oscillator weights at gaps $`2,\sqrt6`$. For a smooth compact polarization distribution small compared with wavelength, scale the coupling by $`\sqrt{\delta}`$. Write $`g=L_0^T G L_0`$ for the unscaled port. The equation is $`(5-z^2)^2-1-\delta g(z)(5-z^2)=0`$. Each simple positive root $`\Omega`$ moves by $`-\delta g(\Omega)/(4\Omega)+O(\delta^2)`$. Both have nonzero bright overlap. In SI port normalization, integrating dipole flux over solid angle gives $`\Im g=k^3|\int L_0|^2/(6\pi\epsilon_0)`$ to leading size order (equate radiated power to $`\omega\Im g/2`$). Thus the linewidth ratio tends to $`6/4`$ in the weak-coupling, small-source limit. The real frequency shift follows from the same finite-volume Green integral. A static scalar stiffness would have only one positive material line. The example illustrates the algorithm without assigning a phenomenological linewidth to either line.

## Sensitivity of the illustrative widths

The orbital realization is exact for the specified independent-particle response. It does not make the determination of the response orbital free. To isolate what sets the 3:2 ratio, leave the bright and hidden diagonal entries equal to $`a>0`$ and let $`0<c<a`$ be their off-diagonal coupling. With equal bright residues the unperturbed positive roots are $`\sqrt{a\pm c}`$. For fixed nonzero splitting the same implicit differentiation gives the radiative widths proportional to $`\delta(a\pm c)`$ in the small-source limit. Their ratio is $`(a+c)/(a-c)`$, equal to 3:2 only at $`c/a=1/5`$. This derivation is nonuniform in the degenerate limit, where the hidden mode decouples. Assigning actual values requires orbitals and gaps of a chosen confined system or a separate density-to-response theory.

## Context and sources

Inverse-response Pauli kernels and density-based plasmon damping are prior work. I use the inverse-response identity and supply a mass-normalized cell realization, a retarded field port and a split-line linewidth calculation. No prior Commons submission was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1946) · [arXiv 2503.00519](https://arxiv.org/abs/2503.00519) · [arXiv 2102.06174](https://arxiv.org/abs/2102.06174) · [arXiv 2201.03426](https://arxiv.org/abs/2201.03426) · [Source 4](https://pubmed.ncbi.nlm.nih.gov/40393951/)
