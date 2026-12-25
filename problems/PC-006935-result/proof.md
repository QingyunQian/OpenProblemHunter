# Quadratic Mach-Zehnder information with a delayed branch qubit in a mandatory-reset source

A lossless gated collision model with mandatory complete emission and reset every round. Allowed drives are arbitrary prescribed local unitaries within each round, with fresh vacuum inputs and no persistent auxiliary quantum system. A single bin returns after a fixed delay.

Two independent identical sources give $`F_Q=n^2/2+11n/2+O(n^2 2^{-n/2})`$ with mean total photon number $`n+O(n2^{-n/2})`$. Disconnecting the loop with the same controls and collecting its entire output gives $`F_Q=6n+O(1)`$. The coherent memory is a single recirculating vacuum/one-photon mode. No measurement is made during the drive. The specific linear coefficient refers to the fixed swap schedule. More generally every no-return drive subject to mandatory reset has $`F_Q\le16\langle N_{\rm tot}\rangle`$. If the emitter can retain its branch qubit, omitting the swaps gives the very same quadratic signal without feedback. General delay and drive conditions and continuous two-level operation remain open.

## Source specified as local unitaries on traveling modes

Use a rail for a single circulating temporal mode $`d`$ and orthogonal fresh collected modes $`s_j`$ (for example two polarizations with selective routing). The two sources are never coupled before the interferometer. Let the emitter have two two-state factors $`M,A`$, with number states 0 and 1. Its state between interactions is the ground state. Use orthonormal, nonoverlapping time bins. A SWAP below exchanges the vacuum and one-quantum qubit subspaces of a traveling packet and an emitter transition. A resonant exchange of area $`\pi/2`$ implements this on the zero and single excitation sectors up to known phase shifts, which are compensated. No SWAP here has two excitations on entry. Equivalently the SWAP is a boundary scattering unitary on the selected bin. The drive supplies phase coherence and energy.

Seed $`M`$ by a Hadamard and emit it into the loop by exchange with a vacuum packet. Each of $`n`$ identical rounds does the following.

1. Absorb the returning bin into empty $`M`$. The round-trip phase is zero modulo $`2\pi`$ after a fixed phase correction.
2. With $`M=m`$, prepare $`A`$ by a controlled rotation with first column $`(1,i^m)/\sqrt2`$ and second column $`(1,-i^m)/\sqrt2`$. Radiate $`A`$ into fresh $`s_j`$ by exchange.
3. Emit $`M`$ back into a fresh loop packet and reset both transitions by the exchanges.

For example the controlled rotation is a Hadamard followed by a joint phase gate $`\exp(i\pi n_M n_A/2)`$. The comparison restricts hardware as well as drives. Both output exchanges are hardwired. No drive can skip an exchange, retain a quantum flag or act across rounds. With this constraint a return path can carry a flag across the reset. Without that constraint simply keep $`M`$ in the emitter between gates. Each conditional rotation is diagonal on it, so induction gives exactly the same signal state as the feedback circuit, including the terminal success probability after compensating the propagation phase. In that broader class a return path is unnecessary. Fix propagation delay $`\tau>0`$ and a round period equal to the flight time plus the fixed processing time. Time the receive and send windows accordingly. Thus $`T=n\,t_{\rm round}+O(1)`$. At the last return receive the packet and omit re-emission. Apply a Hadamard to $`M`$ and select ground and an empty line. All controls, including the seed and final operations, are independent of $`n`$ apart from their schedule.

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

### Uniform no-return theorem for this hardware

Take the input and output windows as fixed hardware. The two output swaps transfer the complete two-qubit state of the emitter to the signal and the routed rail in fresh vacuum, and leave the emitter in a fixed pure state. In the no-return device future inputs are independent vacua. Between swaps one may use arbitrary externally timed unitary drives on the two-qubit emitter, varying with round. There is no other retained system, optical recycling, collective output postselection, or entangled input. Terminal emitter selection sees only the last round or a fresh boundary system. Under these rules, induction gives a tensor product of outgoing round states, which can be entangled **within** each round. The seed can be counted as its own round. Two such devices produce a product over paired rounds. Tracing out an unwanted rail cannot increase QFI.

For a paired round let $`N_j`$ be the total photon number across both devices and both output rails. It is at most four on the input support. The beam-splitter generator at the convention used here is a sum of number differences in the circular port basis. It commutes with $`N_j`$ and has magnitude at most $`N_j`$ on that sector, including bunching at the output. Hence $`F_{Q,j}\le4\langle N_j^2\rangle\le16\langle N_j\rangle`$. Information adds over product rounds, giving the announced bound for the whole emitted resource. If only the signal is counted, apply the same product argument to that reduced output with maximum two instead of four. Classical mixtures with a parameter-independent drive record obey the same bound by conditioning. This establishes linearity for the whole specified no-return class even when its drive varies with the target duration.

### Sufficient phase and timing conditions

Fix any positive propagation time with synchronous gates and a mode-preserving lossless line. A known constant phase on the returned number bit contributes only a relative phase to the two strings. Replace the drive factor $`i`$ by $`e^{i\alpha}`$. For any fixed $`\sin\alpha\ne0`$ the branch overlap modulus $`|\cos(\alpha/2)|`$ is less than one. Diagonal branch pairs have zero generator mean when equal and opposite means of magnitude $`|\sin\alpha|/2`$ when different. Averaging their squared means over the four pairs gives $`\sin^2\alpha/8`$. Distinct-time insertions therefore give $`F_Q=n^2\sin^2\alpha/2+O(n)`$, since cross-string terms decay exponentially and the round-trip phase has modulus one. This is a sufficient family, with no assertion of necessity for arbitrary sources.

More generally a primitive finite-dimensional repeated source with bounded local photon sectors cannot use this mechanism. If its transfer map has a simple stationary eigenvalue and remaining spectral radius below one, its powers equal the stationary projection plus $`O(r^k)`$ for some $`r<1`$. The two-copy map has the same property. Insert two local generators separated by $`k`$ rounds. The stationary projection factorizes the insertion, and in identical sources each single-generator contraction vanishes by exchange, including at the identical postselected boundaries. The remainder is uniformly $`O(r^{k-1})`$ since the outside powers are bounded and the success probability is bounded below. Summing gives $`O(n)`$, linear also in photon number at nonzero flux. The closed lossless memory explicitly violates primitivity.

## Context and sources

The Markovian-source framework of arXiv:2504.05111 and time-bin feedback methods in QwaveMPS and arXiv:2101.07772 motivate the construction. [The phase-coded source around Eq. (17) of arXiv:2504.05111](https://arxiv.org/pdf/2504.05111#page=6) already uses two ground states, a drive-phase difference and equal-superposition postselection to get quadratic scaling without feedback. Its unique-fixed-point case gives linear scaling. My contribution is to store that branch in one delayed photonic mode, bound the entire mandatory-reset no-return drive class, and evaluate the finite-bin coefficients and success probability. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6935) · [arXiv 2504.05111](https://arxiv.org/abs/2504.05111) · [Source 2](https://quantum-journal.org/papers/q-2026-11-03-2258/pdf/) · [arXiv 2101.07772](https://arxiv.org/abs/2101.07772)
