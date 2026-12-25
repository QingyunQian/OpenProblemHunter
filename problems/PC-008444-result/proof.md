# A nonperturbative subgap vortex spectrum with a zero-mode deletion test and a trivial mimic

Conditional spectrum for a specified circular Fu–Kane core projection, a flat-top pulse and a surrounding off-resonant pair channel. A model-independent uniqueness claim from a harmonic list is impossible.

For gap $`6.25\hbar\omega`$, level spacing $`1.3\hbar\omega`$, drive $`0.9\hbar\omega`$ and damping $`0.12\omega`$, the core radiates odd harmonics 1, 3 and 5 in gap. The third and fifth dipole radiation powers relative to the first are 0.01775 and 0.00000603. Cutting only the zero-mode vertices removes the cold core signal in this model. A trivial pair transition can mimic it exactly.

## Particle-hole-compatible example

Consider one circular Dirac vortex with integral angular labels $`m=-2,\ldots,2`$ retained, including its self-conjugate zero state. In units of drive frequency take the projected BdG Hamiltonian

```math
H(\tau)=b J_z+a\cos\tau J_x,\qquad b=1.3,\quad a=0.9,\quad \tau=\omega t.
```

Here $`J`$ is spin two in angular-label space. The dipole is $`dJ_x`$, with field sign absorbed in $`a`$, and $`\hbar\omega a=d|E_{\rm local}|`$. This chooses adjacent wavefunction overlaps proportional to $`\sqrt{6-m(m+1)}/2`$ as allowed by a linear vector probe. It is an effective choice of radial integrals. The antiunitary $`e^{-i\pi J_y}K`$ squares to one and reverses all three generators. The unpaired zero has a remote partner outside the probe. The two nonzero positive energies lie inside the gap. An illustrative 0.10 THz carrier gives gap 2.58 meV.

For the single-particle covariance use $`\dot F=-i[H,F]-r(F-F_0)`$ with $`r=0.12`$ and cold occupations $`(1,1,1/2,0,0)`$ in increasing $`m`$. This preserves the BdG complement constraint and $`0\le F\le I`$ by the convex propagator formula. In units of $`3d/2`$ (including Nambu half counting), the core polarization is $`x`$ where $`\mathbf v=\operatorname{Tr}(F\mathbf J)/3`$. The exact closed equations are

```math
\dot{\mathbf v}=(a\cos\tau,0,b)\times\mathbf v-r(\mathbf v+\hat z).
```

The difference of solutions contracts as $`e^{-r\tau}`$. On a long plateau the unique periodic solution has $`x,y`$ antiperiodic across half a cycle and $`z`$ periodic there, by a pi rotation about $`z`$. Thus no even harmonics occur. For a finite rectangular 64-cycle pulse one may analyze the final 32 whole cycles. The transient amplitude error is bounded by $`2\exp(-64\pi r)`$ in that window. General envelopes and broken circular symmetry need not give sharp forbidden lines.

## Nonperturbative harmonics

Use coefficients of $`e^{in\tau}`$ and $`D_n=r+in`$. Then

```math
y_n=\frac{-a D_n(z_{n-1}+z_{n+1})}{2(D_n^2+b^2)},\quad x_n=-b y_n/D_n,\quad
D_n z_n=-r\delta_{n0}+a(y_{n-1}+y_{n+1})/2.
```

The even-index system is tridiagonal. Setting $`z`$ zero outside $`[-M,M]`$ and retaining $`y,x`$ through $`M+1`$ leaves residual only at $`\pm(M+2)`$ in exact arithmetic. Its uniform norm is bounded by $`a|y_{M+1}|`$. Convolution with the contracting propagator bounds the uniform solution error by this divided by $`r`$. The script also compares two truncations for roundoff sensitivity. For a subwavelength core in a flat photonic environment the ratios are $`n^4|x_n/x_1|^2`$. The quoted numbers are for the dipole component parallel to the drive. The coherent first line must be separated from incident light.

## Attribution with ordinary states present

At the same field cut just the two links to $`m=0`$, leaving both ordinary adjacent-level vertices and their dynamics. Each remaining connected block starts with scalar covariance and is reset to it, so gives exactly zero polarization. Keeping the links activates the entire ladder. The difference measures all paths requiring the zero state, including those also visiting ordinary levels. Finite temperature or extra branches can give an ordinary signal even in the cut model.

To include a surrounding superconducting background take a gapped pair pseudospin with splitting $`15\hbar\omega>2\Delta`$, the same drive and reset parameters and effective collected weight ten relative to the normalized core. Solve the same Bloch equations at $`b=15`$. Its third coefficient has magnitude about $`1.41\times10^{-5}`$ before weighting versus $`3.99\times10^{-3}`$ for the core. The fifth has magnitude about $`1.07\times10^{-8}`$ versus $`2.65\times10^{-5}`$. Thus even with weight ten at arbitrary phase the background amplitudes are below four percent and one percent respectively in this example. Subtract complex fields measured off vortex before squaring. Increasing the collection area or coupling can spoil these ratios.

Finally a nontopological pair of ordinary fermionic levels with positive energies summing to $`b\hbar\omega`$ has an even sector spanned by vacuum and double occupation. A parity-preserving pair creation plus annihilation dipole and relaxation to vacuum give exactly the same normalized Bloch equation (Pauli matrices divided by two in the Hamiltonian). Multiplicity or dipole calibration fixes the collected scale. Even an entire nonlinear spectrum in this channel therefore cannot uniquely identify a Majorana without independent constraints on levels and vertices.

## Context and sources

The problem motivates a Fu–Kane projection and arXiv:2606.03637 motivates resolving core transitions. I calculate a driven ladder, include the finite-energy vertices and an explicit coherent background, and distinguish model attribution from identification. No earlier Commons answer found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8444) · [arXiv 2606.03637](https://arxiv.org/abs/2606.03637)
