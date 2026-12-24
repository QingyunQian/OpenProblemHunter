# A bulk third-harmonic threshold across a single inversion with matched dispersions

Positive branch for a specified class of four-band trigonal insulators, in an optically thin uniform-field protocol. The observable is the third Fourier amplitude of the current along the trigonal axis.

In units of the hopping energy times charge times layer spacing over reduced Planck's constant per cell, the bulk amplitude exceeds $`0.06a`$ on the inverted side and is below $`0.01a`$ on the trivial side. Here $`a`$ is a specified in-plane momentum fraction. The entire two dispersions, gap, masses and axial edge oscillator strength match. A thickness error bound includes metallic boundary levels.

## A calibrated pair

Use a layered triangular lattice in dimensionless primitive units with $`z=k_z`$, and opposite-parity Kramers doublets at the same center. Use the Dirac matrices $`\Gamma_0=\tau_z`$, $`\Gamma_i=\tau_x\sigma_i`$ for $`i=x,y,z`$. Time reversal is $`i\sigma_y`$ times complex conjugation, inversion is $`\tau_z`$, and proper trigonal rotations rotate spin as a vector. Take a disk about the in-plane origin of radius $`R`$ strictly inside the first zone, of normalized area $`a`$. Use $`r,\hat r`$ for polar radius and radial unit vector there.

Write $`H=E n\cdot\Gamma`$, in units of a positive energy $`W`$. Set $`E=1+\epsilon g`$ on both sides with $`0\le g\le1`$, $`|\partial_z g|\le1`$, even and trigonal with unique nondegenerate minimum zero at the origin. For example divide $`1-\cos z+\sum_{j=1}^3(1-\cos(k\cdot e_j))`$ by eight for the three rotated shortest lattice bonds. Take $`0<\epsilon\le a/10000`$.

Order components as mass, axial, planar. For the inverted endpoint normalize the following vector to unit length

```math
((1-b)-b\cos z,\ b\sin z,\ \sin(2h)\hat r),\qquad b=\sin^2 h.
```

Choose a smooth radial cutoff $`h=\pi/2`$ through $`R`$, decreasing strictly to zero in an annulus of area at most $`a/2000`$, then zero. The squared length is $`1+2b(1-b)(1-\cos z)`$, so $`|\partial_z n|\le1`$. For the trivial endpoint take

```math
n=(\cos(u\sin z),\sin(u\sin z),0)
```

with smooth $`0\le u\le1`$ equal to one near the axis and supported inside a disk of area at most $`a/2000`$. All planar components extend smoothly. These symbols obey the stated symmetries and have rapidly decaying real-space hoppings. At the origin the axial interband matrix elements have identical magnitudes. In-plane linear couplings vanish in both, a restriction relaxed below.

Only the origin changes occupied parity among the eight invariant momenta. To realize a path with just one closing, first expand the region of $`u=1`$ to cover the inverted disk and annulus, still within the zone. Now linearly interpolate the unnormalized trivial and inverted vectors. With $`0<b<1`$ the planar part prevents cancellation in the interior of the interpolation. In the core a cancellation at $`z=0`$ would occur over the entire disk. Remove that degeneracy by adding to the planar entry a term $`s(1-s) k_\parallel`$ times a smooth nonnegative radial cutoff equal to one on the disk and zero past the annulus, with $`s`$ the interpolation parameter. The axial terms in the core have the same sign away from $`0,\pi`$ and the mass is positive at $`\pi`$. This leaves just the origin at $`s=1/2`$. Multiply by $`E`$ and normalize at the gapped endpoints as specified. Thus the strong index changes, and the trivial side contracts to constant parity.

## Current estimate

Prescribe $`z\mapsto z+A`$, $`A=\sin(\omega t)`$, for an integer $`M\ge1`$ cycles starting at zero vector potential. Fix an infrared $`\omega`$ and take $`D=2\pi MW/(\hbar\omega)\le a/20000`$. This is a finite, order-one Brillouin momentum excursion. Use twice the modulus of the normalized complex third Fourier coefficient. For the filled lower pair initially $`P=(1-n\cdot\Gamma)/2`$, the frozen-density current in the convention $`-\partial_z H`$ is

```math
2\int n(k)\cdot\partial_z(E n)(k+A\hat z)\,dk
```

with normalized zone measure. For $`E=1`$ the core on the inverted side gives $`-2a\sin(A)`$, of third amplitude $`4a J_3(1)>0.078a`$ by the first two alternating terms. The trivial side has no corresponding core. Transition and small-disk errors in amplitude are each at most $`4a/2000`$ on the relevant side. Restoring dispersion costs at most $`8\epsilon`$. Unitary evolution gives $`\|P(t)-P\|_1\le4D(1+\epsilon)`$ at each momentum by the integrated commutator, costing at most $`8D(1+\epsilon)(1+2\epsilon)`$. This proves the stated thresholds. An absolute current uncertainty below $`0.01a`$ in the extracted amplitude still allows a threshold $`0.035a`$. Small symmetry-preserving perturbations in the uniform symbol and axial derivative norms, including small common planar Dirac terms followed by spectral flattening to $`E`$, preserve strict separation by continuity of the gapped projector and finite-time evolution.

## Boundary control

Here is one computable thickness criterion. At fixed in-plane momentum write $`H=\sum h_l e^{ilz}`$ and put $`B_j=\sup_{k_\parallel}\sum_l |l|^j\|h_l\|`$ for $`j=1,2`$. Compare an $`L`$-layer periodic sample (twist the hopping phases also at the seam) with its open compression. At any drive the trace norms of their Hamiltonian and current differences are bounded by $`4B_1`$ and $`4B_2`$, since each shift loses at most $`|l|`$ rows of blocks. At zero chemical potential let $`Q,P_L`$ fill the open and periodic negative spectra, respectively, with arbitrary zero-level occupations by projectors. Energy minimization gives

```math
\|Q-P_L\|_2^2\le {\rm Tr}\,H_{\rm per}(Q-P_L)\le 4B_1,
```

where the first inequality follows by the unit periodic gap and the second by open minimization and $`\|Q-P_L\|\le1`$. The initial trace distance is at most $`4\sqrt{LB_1}`$. Integrating the driven difference adds at most $`8DB_1`$. Thus the open-sample amplitude error relative to periodic is bounded by

```math
2[B_1(4\sqrt{LB_1}+8DB_1)+4B_2]/L.
```

For comparison to infinite bulk add $`4\pi C/L`$ where $`C`$ bounds the derivative of the single-momentum current expectation in $`z`$ uniformly in time, by a periodic rectangle rule. One can use $`C=(2+4DB_1)B_1+2B_2`$ from differentiating the initial projector and the propagator. Choose the thickness so the sum is below $`0.01a`$. This includes boundary occupation and driven currents without assigning a penetration length. It concerns a prescribed internal field and current density, requiring separate optical calibration if used with external yields.

## Context and sources

The Bi2Se3 HHG work motivates separating surface and bulk. I use the Fu–Kane parity criterion. I found no earlier Commons submission giving this paired texture construction and quantitative separation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5971) · [arXiv 2604.06051](https://arxiv.org/abs/2604.06051) · [arXiv cond-mat/0611341](https://arxiv.org/abs/cond-mat/0611341)
