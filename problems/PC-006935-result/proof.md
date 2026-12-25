# A one-bin coherent return changes the Mach-Zehnder Fisher information from linear to quadratic

Existence for a periodically driven finite-level emitter with a lossless return rail and a collected rail of the same waveguide. Fixed delay, fixed gates, unentangled vacuum inputs and constant-probability terminal selection.

Two independent identical sources give $`F_Q=n^2/2+11n/2+O(n^2 2^{-n/2})`$ with mean total photon number $`n+O(n2^{-n/2})`$. Disconnecting the loop with the same controls and collecting its entire output gives $`F_Q=6n+O(1)`$. The coherent memory is a single recirculating vacuum/one-photon mode. No measurement is made during the drive.

## Source specified as local unitaries on traveling modes

Use a rail for a single circulating temporal mode $`d`$ and orthogonal fresh collected modes $`s_j`$ (for example two polarizations with selective routing). The two sources are never coupled before the interferometer. Let the emitter have two two-state factors $`M,A`$, with number states 0 and 1. Its state between interactions is the ground state. Use orthonormal, nonoverlapping time bins. A SWAP below exchanges the vacuum and one-quantum qubit subspaces of a traveling packet and an emitter transition. A resonant exchange of area $`\pi/2`$ implements this on the zero and single excitation sectors up to known phase shifts, which are compensated. No SWAP here has two excitations on entry. Equivalently the SWAP is a boundary scattering unitary on the selected bin. The drive supplies phase coherence and energy.

Seed $`M`$ by a Hadamard and emit it into the loop by exchange with a vacuum packet. Each of $`n`$ identical rounds does the following.

1. Absorb the returning bin into empty $`M`$. The round-trip phase is zero modulo $`2\pi`$ after a fixed phase correction.
2. With $`M=m`$, prepare $`A`$ by a controlled rotation with first column $`(1,i^m)/\sqrt2`$ and second column $`(1,-i^m)/\sqrt2`$. Radiate $`A`$ into fresh $`s_j`$ by exchange.
3. Emit $`M`$ back into a fresh loop packet and reset both transitions by the exchanges.

For example the controlled rotation is a Hadamard followed by a joint phase gate $`\exp(i\pi n_M n_A/2)`$. The return is essential because the emitter retains no flag between rounds. Fix propagation delay $`\tau>0`$ and a round period equal to the flight time plus the fixed processing time. Time the receive and send windows accordingly. Thus $`T=n\,t_{\rm round}+O(1)`$. At the last return receive the packet and omit re-emission. Apply a Hadamard to $`M`$ and select ground and an empty line. All controls, including the seed and final operations, are independent of $`n`$ apart from their schedule.

## Conditional state and rate

Define $`u=(|0\rangle+|1\rangle)/\sqrt2`$, $`w=(|0\rangle+i|1\rangle)/\sqrt2`$, $`s=\langle u|w\rangle=(1+i)/2`$. Immediately before the last Hadamard the state is

```math
(|0\rangle_M u^{\otimes n}+|1\rangle_M w^{\otimes n})/\sqrt2.
```

Selection has probability $`(1+\mathrm{Re}\,s^n)/2`$ and produces the normalized sum of the two strings. The two-source success probability tends to $`1/4`$. A residual constant phase per round merely multiplies the second branch by a unit scalar depending on the round count and leaves the exponential bounds unchanged. The diagonal photon count per bin is $`1/2`$ in either string. Any off-diagonal single-bin insertion carries $`s^{n-1}`$ or its conjugate, giving the mean in the summary.

## Why the chosen phases matter

For the real rotation use $`G=\sum_j g_j`$, $`g_j=i(a_j^\dagger b_j-b_j^\dagger a_j)`$ up to an irrelevant overall sign. Exchange of the identical inputs reverses $`G`$, so its mean vanishes. The state before the rotation is pure and the success rate is independent of the interferometer parameter. Therefore $`F_Q=4\langle G^2\rangle`$ with the angle as defined in the question, not the half angle.

In a branch pair $`(x,y)\in\{u,w\}^2`$ the single-bin generator mean is $`-2\,\mathrm{Im}(\langle a\rangle_x^*\langle b\rangle_y)`$ with the displayed sign. These means are $`0,0,1/2,-1/2`$ in some order. In each pair

```math
\langle g^2\rangle=\langle n_a+n_b+2n_a n_b-a^{\dagger 2}b^2-b^{\dagger 2}a^2\rangle=3/2.
```

One must allow intermediate double occupation at the beam splitter. A qubit truncation applied **before** squaring $`g`$ loses this term. Distinct bins factor within each branch pair. Averaging over the four diagonal pairs thus gives $`3n/2+n(n-1)/8`$ for $`\langle G^2\rangle`$. Every cross term differs on at least one entire string and leaves at least $`n-2`$ untouched slots on it. Matrix elements of each one- or two-bin insertion between these finite-input states are bounded by a constant. With the normalization correction the error is $`O(n^2 |s|^{n-2})`$. This proves the formula. Choosing two opposite real field amplitudes would instead make every branch mean zero for this interferometer.

## Open the return path

Replace the returning inputs by vacuum and collect the outgoing loop rail too, without measuring it. The seed is one independent $`u`$ bin. Every round now has $`M=0`$ on arrival and radiates $`u`$ in the signal and vacuum in the return output. Final success is $`1/2`$ per source. The identical input pairs have generator mean zero in every bin, giving exactly $`6(n+1)`$ including the seed. With the loop closed, by contrast, the two-bin correlations of the generator approach $`1/8`$ at arbitrary separation. No asymptotic growth of the memory dimension or delay is involved.

More generally a primitive finite-dimensional repeated source with bounded local photon sectors cannot use this mechanism. If its transfer map has a simple stationary eigenvalue and remaining spectral radius below one, its powers equal the stationary projection plus $`O(r^k)`$ for some $`r<1`$. The two-copy map has the same property. Insert two local generators separated by $`k`$ rounds. The stationary projection factorizes the insertion, and in identical sources each single-generator contraction vanishes by exchange, including at the identical postselected boundaries. The remainder is uniformly $`O(r^{k-1})`$ since the outside powers are bounded and the success probability is bounded below. Summing gives $`O(n)`$, linear also in photon number at nonzero flux. The closed lossless memory explicitly violates primitivity.

## Context and sources

The Markovian-source framework of arXiv:2504.05111 and time-bin feedback methods in QwaveMPS and arXiv:2101.07772 motivate the construction. The specific phase-coded branches, loop-open comparison, postselection estimate and interferometric coefficient are derived here. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6935) · [arXiv 2504.05111](https://arxiv.org/abs/2504.05111) · [Source 2](https://quantum-journal.org/papers/q-2026-11-03-2258/pdf/) · [arXiv 2101.07772](https://arxiv.org/abs/2101.07772)
