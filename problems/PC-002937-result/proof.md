# Thermal history encoding at bounded term norm and a decoder support obstruction

**Partial result**. Partial result for a unary history with bounded individual term norm and polynomially growing incident strength. An explicit Gibbs marginal estimate and a separate converse concern different strength and readout requirements.

At any fixed $`\beta>0`$, private spins give inverse-polynomial trace error for raw snapshots at polynomial cost, with term locality at most six. For the identity history a physical implementation of each logical flip must touch sufficient total interaction strength for constant joint probability of acceptance and the all-zero answer. The proof bounds the costs even for unequal supports.

## Thermal amplification lemma

Let $`H_0=\sum_{j=1}^m P_j`$ be frustration free on $`N`$ qubits with projector terms, unique ground state $`\psi`$ and gap $`\Delta`$. Add $`R`$ private qubits per term, with Hamiltonian

```math
H=-\sum_{j,l}(I-P_j)\otimes Z_{jl}.
```

The interactions have distinct supports through their private qubits, norm one and zero partial trace over their private spin. They cannot be collected as copies of a bare data penalty. One may expand each local factor in a fixed Pauli basis with bounded coefficients.

Put $`c=\log\cosh\beta>0`$. For the Gibbs state with data marginal $`\rho`$,

```math
R c\,\operatorname{tr}(\rho H_0)\le N\log2.
```

Indeed maximize entropy minus $`\beta`$ times energy. The trial ground vector times independent spins in field one gives $`mR\log(2\cosh\beta)`$. For the upper bound use the chain rule and strong subadditivity to bound joint entropy by data entropy plus the sum of single private-spin entropies conditioned on the data. For spin $`(j,l)`$ further replace the conditioning data by the classical outcome of measuring $`P_j`$, increasing conditional entropy by data processing. This preserves that spin's energy expectation in the two branches. Conditional on pass ($`P_j=0`$) its maximum entropy minus scaled energy is $`\log(2\cosh\beta)`$, on fail just $`\log2`$. Averaging gives the claimed inequality. Each conditioning is used in a separate scalar upper bound, so incompatibility of different tests has no effect.

Consequently trace distance to $`\psi`$ is at most $`\sqrt{N\log2/(R c\Delta)}`$ by the spectral gap and pure-state fidelity bound. Almost all thermal weight may lie outside the ground space of the **enlarged** Hamiltonian.

## Explicit clock and gap

Compile to one- and two-qubit gates $`U_1,\ldots,U_T`$ on the known all-zero input, including preparation gates if needed. Let $`L=T+1\ge2`$. Use legal unary times $`1^t0^{T-t}`$ with fixed exterior bits one and zero. Penalize each adjacent 01 and penalize each work one conditional on the first clock bit being zero. For gate $`j`$ use the propagation projector on clock positions $`j-1,j,j+1`$ with patterns $`a=100,b=110`$,

```math
\tfrac12(|a\rangle\langle a|\otimes I+|b\rangle\langle b|\otimes I-|b\rangle\langle a|\otimes U_j-|a\rangle\langle b|\otimes U_j^\dagger).
```

Drop fixed exterior bits. The legal subspace is invariant and illegal configurations cost at least one. Undoing prefix unitaries in the legal subspace gives half the path Laplacian for propagation and the input penalties at vertex zero. The unique zero vector after restoring prefixes is the equal superposition of the desired snapshots with their clocks.

For any nonzero input bit string the quadratic form on a clock vector $`x`$ dominates $`|x_0|^2+\sum|x_{i+1}-x_i|^2/2`$. By telescoping and Cauchy-Schwarz its norm squared is at most $`2L|x_0|^2+2L^2\sum|x_{i+1}-x_i|^2`$. For the zero-input sector orthogonal to the constant vector, average $`x_i-x_j`$ over $`j`$ to obtain the same gap bound. Hence $`\Delta\ge1/(4L^2)`$ suffices. All tests have locality at most five.

Given target conditional trace error $`0<\epsilon<1`$, take

```math
R=\left\lceil64 N L^4\log2/(c\epsilon^2)\right\rceil.
```

Then the data distance is at most $`\epsilon/(4L)`$. Each time probability differs from $`1/L`$ by at most this distance. Projecting onto any fixed time contracts trace norm, so normalizing costs at most three times this distance divided by the actual time probability in trace distance (even the looser constant three suffices). The result is at most $`\epsilon`$. Reading an ordinary clock and discarding the private spins therefore works for every step, including the final one, with polynomial overhead.

## Why strengthening the locality requirement matters

Suppose instead $`\sum_{X\ni i}\|h_X\|\le J`$ on every raw work qubit. For a Gibbs state $`\sigma`$, flipping one work bit gives $`\sigma_i=X_i\sigma X_i`$ with $`D(\sigma_i\Vert\sigma)\le2\beta J`$ by unitary entropy invariance and the Gibbs logarithm. Consider the identity circuit on $`n`$ bits. Let $`p`$ be probability of an accepted clock and raw all-zero work outcome, with clock readout disjoint from the work register. Let $`q_i`$ be the same probability with exactly bit $`i`$ wrong. In $`\sigma_i`$ this latter event has probability $`p`$. Binary data processing yields

```math
2\beta J\ge p\log(1/q_i)-\log2.
```

Some $`q_i\le1/n`$, so $`p\le(2\beta J+\log2)/\log n`$. This rules out bounded-incidence, constant overall acceptance and accurate raw readout together. Encoded logical recovery changes the event structure and is outside that obstruction.

## Why the strength condition matters even with ancillas

The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7003#issuecomment-8056983914) points out a simpler alternative for the termwise interpretation. Take $`H'=\sum_{j,l}P_j(3+Z_{jl})/4`$. In each classical ancilla sector $`H'\ge (R/2) H_0`$, even when the projectors do not commute. The unique data ground vector has energy zero in every sector. The excited Gibbs weight conditional on that sector is at most $`(2^N-1)e^{-\beta R\Delta/2}`$, hence the same holds after tracing. This demonstrates the freedom to amplify a data coupling by splitting it among new supports. The entropy argument above imposes the additional restriction of zero partial trace on each private spin. Neither construction keeps incident strength bounded.

## Decoder obstruction with heterogeneous costs

Let $`E_0,E_1,\dots,E_n`$ be exclusive effects of one readout (sum at most the identity), corresponding to acceptance with zero or with exactly one logical error. Suppose that on the **physical Gibbs system** there are unitaries $`U_i`$ supported on $`S_i`$ satisfying $`U_i^\dagger E_i U_i=E_0`$. Write $`p=\operatorname{tr}\sigma E_0>0`$, $`q_i=\operatorname{tr}\sigma E_i`$ and
```math
\Lambda_i=\sum_{X:X\cap S_i\ne\varnothing}\|h_X\|.
```
A term touching several support sites is counted once. The Gibbs logarithm and unitary invariance of entropy give
```math
D(U_i\sigma U_i^\dagger\Vert\sigma)
=\beta\operatorname{tr}\sigma(U_i^\dagger H U_i-H)
\le 2\beta\Lambda_i .
```
Binary data processing using $`E_i`$ bounds this from below by $`p\log(1/q_i)-h(p)`$, with binary entropy in nats. Consequently
```math
\sum_i \exp[-(2\beta\Lambda_i+h(p))/p]\le\sum_i q_i\le1-p.
```
For example, at most $`(1-p)\exp[(2\beta B+h(p))/p]`$ of the flips can have cost at most $`B`$. This statement does not assume a uniform site bound.

To translate to support size impose $`\sum_{X\ni j}\|h_X\|\le J`$ on **every** site in $`\bigcup_i S_i`$, including any touched clock, ancillary and code qubits. Then $`\Lambda_i\le J|S_i|`$. For $`J>0`$ and maximum size $`r`$,
```math
r\ge\frac{p\log(n/(1-p))-h(p)}{2\beta J}
\ge\frac{p\log n-\log 2}{2\beta J}.
```
Here $`p<1`$ follows from full rank and the effect relations. For a depth-$`d`$ unitary decoder with disjoint gates of arity at most $`k\ge2`$ in each layer, and acceptance on separate clock outputs, conjugate the logical output flip backwards to get $`r\le k^d`$. Under the strength assumption just stated, constant positive success and bounded $`\beta J`$ require $`d\ge\log_k\log n-O(1)`$. External initialized ancillas need not admit this Gibbs-system conjugation.

**Why the stronger hypothesis is necessary.** Take idle raw work bits and auxiliary bits in fields $`-hZ`$. Swap all pairs before reading the work outputs and always accept. For $`2\beta h=2\log n`$, $`p=(1+n^{-2})^{-n}\to1`$, although the incident strength on the original work sites is zero. The backwards flips touch precisely the auxiliary bits. Their incident strength grows, as the cost inequality requires.

## Context and sources

[Elizabeth Crosson, Universal quantum computation in thermal equilibrium, PIRSA 18010085 (2018)](https://pirsa.org/18010085) ([slides](https://pdf.pirsa.org/files/18010085.pdf), pp. 2, 15–18, 20) already announced a finite-temperature history encoding with bounded-strength local terms and polynomial overhead, in joint work with Tomas Jochym-O’Connor and John Preskill. The slides describe local clocks, dressed stabilizers, a self-correcting code, coherent measurement and classical post-processing. They outline a code-based argument below a thermal threshold. The abstract’s interaction-strength wording does not by itself specify an incident-norm sum, and I have not established a quantitative equivalence of that construction to the raw trace-distance test here. I make no priority claim for the general idea or assertion that bounded-strength encoded recovery is open.

The comparison here uses an ordinary clock measurement and discards the added spins. There is no error-correcting decoder. The variational argument proves the stated trace bound for the noncommuting terms and quantifies the growing incident strength. The converse assumes exclusive accepted events and physical conjugations, so it cannot decide the general code-based scenario.

This builds on the unary Feynman-Kitaev clock. Related work includes noisy ground-state circuit encodings (2309.16475), thermal preparation (2403.12691) and sampling advantage at constant temperature (2404.14639). Here a conditional entropy inequality amplifies a noncommuting projector Hamiltonian at fixed temperature.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2937) · [arXiv 2309.16475](https://arxiv.org/abs/2309.16475) · [arXiv 2403.12691](https://arxiv.org/abs/2403.12691) · [arXiv 2404.14639](https://arxiv.org/abs/2404.14639)
