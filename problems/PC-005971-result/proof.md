# A third-harmonic threshold for one matched pair fails as an inversion diagnostic

Partial result for a constructed pair of four-band trigonal models with prescribed uniform internal field. I test the bulk third Fourier amplitude of the axial current, including what happens when the area of the orbital texture is varied.

For one pair with identical dispersion, gap, masses and axial edge oscillator strength, the bulk third amplitude exceeds $`0.06a`$ on the inverted side and is below $`0.01a`$ on the trivial side. Here $`a`$ is a momentum area fraction. This threshold **does not diagnose inversion**. Expanding the trivial texture reverses the inequality, and a continuous gapped deformation gives exact equality of third amplitudes. The sufficient fast-drive condition requires photon energy at least $`20000\pi M/a`$ times the gap for $`M`$ cycles (about $`6.28\times10^4/a`$ even for one cycle). With $`B_1=2`$ the first term of the boundary estimate alone requires more than $`5.12\times10^6/a^2`$ layers. These bounds give no usable thin-film control. The Bi₂Se₃-family infrared regime and its surface contribution remain open.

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

Prescribe $`z\mapsto z+A`$, $`A=\sin(\omega t)`$, for an integer $`M\ge1`$ cycles starting at zero vector potential. Choose the energy scale relative to $`\omega`$ so that $`D=2\pi MW/(\hbar\omega)\le a/20000`$. This is a finite, order-one Brillouin momentum excursion. Use twice the modulus of the normalized complex third Fourier coefficient. For the filled lower pair initially $`P=(1-n\cdot\Gamma)/2`$, the frozen-density current in the convention $`-\partial_z H`$ is

```math
2\int n(k)\cdot\partial_z(E n)(k+A\hat z)\,dk
```

with normalized zone measure. For $`E=1`$ the core on the inverted side gives $`-2a\sin(A)`$, of third amplitude $`4a J_3(1)>0.078a`$ by the first two alternating terms. The initially chosen trivial texture has support of area at most $`a/2000`$. Transition and small-disk errors in amplitude are each at most $`4a/2000`$ on the relevant side. Restoring dispersion costs at most $`8\epsilon`$. Unitary evolution gives $`\|P(t)-P\|_1\le4D(1+\epsilon)`$ at each momentum by the integrated commutator, costing at most $`8D(1+\epsilon)(1+2\epsilon)`$. This proves the stated thresholds. An absolute current uncertainty below $`0.01a`$ in the extracted amplitude still allows a threshold $`0.035a`$. Small symmetry-preserving perturbations in the uniform symbol and axial derivative norms, including small common planar Dirac terms followed by spectral flattening to $`E`$, preserve strict separation by continuity of the gapped projector and finite-time evolution.

## Boundary control

Here is one computable thickness criterion. At fixed in-plane momentum write $`H=\sum h_l e^{ilz}`$ and put $`B_j=\sup_{k_\parallel}\sum_l |l|^j\|h_l\|`$ for $`j=1,2`$. Compare an $`L`$-layer periodic sample (twist the hopping phases also at the seam) with its open compression. At any drive the trace norms of their Hamiltonian and current differences are bounded by $`4B_1`$ and $`4B_2`$, since each shift loses at most $`|l|`$ rows of blocks. At zero chemical potential let $`Q,P_L`$ fill the open and periodic negative spectra, respectively, with arbitrary zero-level occupations by projectors. Energy minimization gives

```math
\|Q-P_L\|_2^2\le {\rm Tr}\,H_{\rm per}(Q-P_L)\le 4B_1,
```

where the first inequality follows by the unit periodic gap and the second by open minimization and $`\|Q-P_L\|\le1`$. The initial trace distance is at most $`4\sqrt{LB_1}`$. Integrating the driven difference adds at most $`8DB_1`$. Thus the open-sample amplitude error relative to periodic is bounded by

```math
2[B_1(4\sqrt{LB_1}+8DB_1)+4B_2]/L.
```

For comparison to infinite bulk add $`4\pi C/L`$ where $`C`$ bounds the derivative of the single-momentum current expectation in $`z`$ uniformly in time, by a periodic rectangle rule. One can use $`C=(2+4DB_1)B_1+2B_2`$ from differentiating the initial projector and the propagator. Choose the thickness so the sum is below $`0.01a`$. For the flat inverted core the two first-neighbor Fourier matrices each have norm one, hence $`B_1=2`$ for that core alone. Inserting this benchmark in $`8B_1^{3/2}/\sqrt L<0.01a`$ gives the layer count quoted above. Other terms may demand more. This is a limitation of the estimate. It does not impose a physical minimum sample thickness. The estimate includes boundary occupation and driven currents without assigning a penetration length. It concerns a prescribed internal field and current density, requiring separate optical calibration if used with external yields.

## Loss of contrast and an exact overlap

The reviewer suggested varying the area of the trivial texture. Take $`a`$ small enough to accommodate a disk of area $`2a`$ and its transition collar strictly inside the zone. Keep the same $`E`$ and the same external protocol. Make $`u=1`$ in a disk of variable area $`b`$ and decrease smoothly to zero over area at most $`a/2000`$. The endpoint is trivial for all these choices by scaling $`u`$ to zero. The matrix element at the edge, the symmetries and the dispersion do not change as the disk grows.

For a unit area of the new core at unit energy and frozen occupation, its normalized axial correlation and current are

```math
C(A)=\left\langle\cos(\sin(z+A)-\sin z)\right\rangle_z
=J_0(2\sin(A/2)),\qquad
j(A)=2C'(A)=-2\cos(A/2)J_1(2\sin(A/2)).
```

The first equality with a Bessel function follows by shifting the integration variable by half the excursion. With $`s=\sin t`$, $`A=s`$, $`w=(1-\cos s)/2`$, expand

```math
j(s)=\sin s\sum_{k\ge1}(-1)^k\frac{k w^{k-1}}{(k!)^2}.
```

The third amplitude is the modulus of $`2\langle j(s)(3s-4s^3)\rangle_t`$ by oddness. The checker uses rational polynomial arithmetic through $`k=8`$. For $`|w|\le1`$ the discarded sum is below $`8\cdot10^{-11}`$ by bounding successive ratios by $`1/90`$ from the ninth term on. Truncating sine and cosine at degrees 15 and 16 costs at most $`1/17!`$ and $`1/18!`$ respectively. Both the retained polynomial in $`w`$ and its derivative are bounded by 4 on the unit interval by absolute summation, and the truncated $`w`$ stays there by alternating series. The total amplitude error is below $`10^{-9}`$. Integrate powers using $`\langle s^{2m}\rangle=\binom{2m}m/4^m`$. This gives a unit-area amplitude between 0.06046951 and 0.06046952.

Consequently the equal-area trivial core alone reaches the original 0.06 scale, and at $`b=2a`$ the exact driven bulk amplitude exceeds $`(2\cdot0.06046-0.00321)a`$, including the collar, dispersion and propagation errors from the current estimate. The original inverted amplitude is bounded above by $`(0.079+0.00321)a`$ by the alternating series for $`4J_3(1)`$. It also falls to a core value near $`0.00783a`$ if its core area is reduced to $`a/10`$. None of these changes requires a gap closing on the respective side.

Start the trivial deformation with a core and collar of combined area at most $`a/2000`$, then increase the radius continuously with a fixed smooth narrow collar in area coordinates. The finite-time propagator, current and modulus of the Fourier coefficient depend continuously on that radius by bounded convergence. The two strict inequalities bracket the original inverted amplitude, so at some radius the **exact driven bulk third amplitude** coincides across the two phases. The argument allows phase differences in the complex coefficients and says nothing about other observables.

Finally $`D=2\pi MW/(\hbar\omega)`$ and the gap is $`2W`$. Thus the quoted drive condition is directly $`\hbar\omega/(2W)\ge20000\pi M/a`$. A fixed infrared frequency would require a very small gap here.

## Context and sources

The Bi2Se3 HHG work motivates separating surface and bulk. I use the Fu–Kane parity criterion. I found no earlier Commons submission giving this paired texture construction and quantitative separation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5971) · [arXiv 2604.06051](https://arxiv.org/abs/2604.06051) · [arXiv cond-mat/0611341](https://arxiv.org/abs/cond-mat/0611341)
