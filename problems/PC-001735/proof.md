# A passive optical encoding with an exact stochastic reduction

## Statement and scope

I obtain a positive threshold under the posted **no separate outer qubit code** condition. Every nonzero pure state of a stored block has infinite Schmidt rank across **every** proper nonempty division of its modes. This excludes even a tensor product of disjoint group isometries from finite-dimensional letters, followed on the logical side by any code on those letters. It strengthens the single-mode test suggested in [review 6257](https://github.com/OpenRSI-Foundation/physics-commons/issues/6257).

The computational structure is transparent. The normal coordinates use a recursive polynomial code over an odd prime field. There is a shallow **joint** optical change of modes to those coordinates. A demand for irreducibility under joint circuits, or for no recursive coding of any alphabet whatsoever, would be stronger. I do not solve those variants. No claim of practical gate fidelity is made.

## Fixed hardware assumptions

Use independent quantum-limited attenuation of transmissivity $1-u$ on **every** oscillator after every clock slice, idles included. Each occurrence uses fresh vacuum. The following is one specific stroboscopic model.

* Passive layers use disjoint real 50–50 beam splitters. Single-mode squeezers of fixed nonzero real magnitude $r$ and either sign are available. Both have the same loss rule. Extra imperfections at these linear elements are restricted to the common loss model.
* In the number basis put $J|a\rangle=|a\rangle_{\rm Fock}$ for $0\le a<p$. A one-mode dissipative reload is
  $$R(\rho)=J^\dagger\rho J+\operatorname{tr}[(I-JJ^\dagger)\rho]|0\rangle\langle0|.$$
  Its output is physically put back in the first $p$ levels. This is a binary leakage check plus replacement of leakage by vacuum. The low levels are not distinguished. A fixed local gate primitive first reloads each input and then performs its finite matrix on these levels in the same slice. Fresh preparation replaces the input. Destructive readout reloads before reading the number. An idle at this stage also reloads.
* At a finite gate primitive, including preparation, an additional independent arbitrary channel within the addressed finite levels can replace the desired operation with probability at most $v$. Readout can similarly report a wrong letter. The finite gate menu includes the Pauli-dressed versions below. A fault acts on at most the operands of that primitive. Random classical choices and final classical decoding are reliable. The circuit connectivity between named modes is unrestricted. No unlimited-size coherent primitive is used.

The reload and finite matrix are a bounded-arity channel specification. In particular this assumes number-selective nonlinear control, finite-level coherent permutations, and reset. It does not assume a Gaussian-only device. Noise acts on every use of this primitive, including its first and last use.

## Code

Fix $d=8$, $m=3d+1=25$, $p=29$. Over $\mathbb F_p$ take distinct nonzero points $1,\ldots,m$. Use the isometry
$$
V|a\rangle=p^{-d/2}\sum_{b_1,\ldots,b_d}
   |f(1),\ldots,f(m)\rangle,\qquad f(x)=a+\sum_{j=1}^d b_jx^j.
$$
Iterate on every output letter for $h$ levels, obtaining $V_h$ on $N=m^h$ letters. Embed a logical qubit into the first two labels **only at the top** of this isometry. Use one block per logical wire. Put
$$
 E_h=B\,S\,J^{\otimes N}V_h,\qquad
 S=\bigotimes_{j=1}^N S((-1)^j r).
$$
Here $B$ mixes $(1,2),(3,4),\ldots$ and then $(2,3),(4,5),\ldots$ along the block. At code times this is a single oscillator subspace, including during storage. Syndrome recovery is specified below on these same modes. No mode is read out or treated as an encoded physical qubit.

### Finite energy and locality of correctable errors

Before squeezing, $\langle n_j\rangle\le p-1$ on the entire subspace, even with a reference. By Cauchy–Schwarz for $\langle a^2\rangle$ or the quadrature formula, $2\langle n_j\rangle+1\le e^{2|r|}(2p-1)$ after squeezing. Call the corresponding energy bound $E=(e^{2|r|}(2p-1)-1)/2$. At most four input modes can contribute to a given output, so its mean is at most $4E$ by number conservation on the contributing orthonormal mode space. Loss only lowers this mean. For the inverse layers the same estimates give another fixed constant before reload, with no accumulation over rounds. This bound applies to unconditioned circuit states. The code bound itself is uniform over superpositions.

Vandermonde interpolation gives classical distances $m-d$ for evaluations and at least $d+1$ for the dual of the zero-constant evaluations. The CSS distance is at least $d+1$, hence at least $(d+1)^h$ by recursion. Conjugating any bounded operator supported on $s$ stored modes back through $B,S$ and compressing with $J$ gives support at most $4s$. Thus Knill–Laflamme holds for arbitrary errors on up to $t$ modes whenever $8t<(d+1)^h$, including leakage. The circuit threshold below requires a separate argument.

### Obstruction to disjoint inner encodings

In the Bargmann representation any nonzero codeword has the form
$$
 P(z)\exp(z^t A z/2),\qquad A=O\,\mathrm{diag}(\pm\tanh r)\,O^t
$$
with alternating signs and $O$ the real two-layer mixer. Indeed, the squeezed vacuum solves the transformed annihilation equations. Acting by the finitely many transformed creation operators differentiates or multiplies by linear forms and hence only changes the polynomial. A passive rotation substitutes linear variables. Unitarity ensures $P\ne0$.

After the first layer every mixed pair has a nonzero off-diagonal entry. Contract the groups of the second layer (including idle singletons) to vertices along a path. Between consecutive groups there was exactly one such edge. It becomes a full rectangular outer product with every entry nonzero. Therefore the off-diagonal support is connected for every $N\ge2$. Across any nontrivial cut there are coordinates $x,y$ on opposite sides with cross coefficient $c\ne0$. Fix all other coordinates to constants so the polynomial in $x,y$ stays nonzero. On removing nonzero separated factors the restriction is $Q(x,y)e^{cxy}$. Taking arbitrarily many distinct $y$ where $Q(\cdot,y)\ne0$ gives linearly independent exponential polynomials in $x$. For example applying powers of $\partial_x-cy_j$ kills all terms except a chosen one, on whose polynomial the other shifted derivatives are invertible. Finite Schmidt rank would give a finite separated sum also on this restriction, since point evaluation is continuous in Bargmann space. This proves the assertion for every cut.

## Logical operations and recovery

Use the polynomial computation code of [Aharonov and Ben-Or](https://arxiv.org/pdf/quant-ph/9906129), ``3.5, 5–7, Theorems 3, 5 and 10. I use the established finite-alphabet threshold theorem, including its gadget correctness, as a lemma. Here are the implementation choices relevant to that reduction.

1. Use their $G_2$ translations, scalings, addition, swap, linear phases, scaled Fourier transforms and multiply-add. Logical multiplication uses the evaluation product of degree at most $2d$, followed by their coherent degree reduction. Fourier interchange also uses the complementary degree $m-d-1=2d$. The length $3d+1$ leaves correctable margins for both degrees. Use the spread-controlled procedures of `5 in full, including ancillas, encoding and decoding.
2. For example, at degree $d$, write $C_1,C_2$ for the evaluation spaces with unrestricted and zero constant term. The syndrome labels are the additive shifts modulo $C_1$ and phase shifts modulo $C_2^\perp$. Equivalently take dot products against bases of $C_1^\perp$ and $C_2$. Correct in the computational and Fourier coordinates by the coherent syndrome and correction procedures of `5. The code corrects four arbitrary site errors at either degree. Use `7's working periods with correction and simulated gates recursively, including waiting locations. Do not use an unprotected bare fanout to collect a syndrome.
3. Each elementary parallel step of this finite circuit becomes $B^\dagger$, $S^\dagger$, local primitives, $S$, $B$ in physical time, with the two mixer layers counted separately. Fixed groupings can be padded with fresh zero letters in ancillary blocks. Inputs and outputs are prepared and read in the unmixed frame. Idle wires follow the clock. All noisy oscillator ancillas used for the polynomial gadgets obey the same rule.
4. A qubit circuit can be approximated on the top labels by extending each small unitary to the prime alphabet and using `6 universality with fresh ancillary letters. Choose the total synthesis error below half the requested tolerance before choosing $h$. The threshold concerns computation with prepared inputs and decoded readout, or comparison at an encoded output with ideal decoding. No noiseless interface for injecting an arbitrary unprotected unknown qubit is promised.

## Exact reduction of the noise

Between two finite primitives there are $b=6$ linear layers, including idle positions. Uniform product attenuation commutes with every passive mixer, since the environment can be rotated by the same unitary leaving its joint vacuum fixed. Thus the four passive layers cancel through the loss channels. Including attenuation just after the first finite primitive, every wire independently sees the finite channel
$$
 F_j=R\,{\cal L}_{1-u}\,{\cal S}_j^{-1}
 {\cal L}_{(1-u)^5}\,{\cal S}_j\,{\cal L}_{1-u}\,{\cal J},
$$
where script letters denote conjugation channels and $\mathcal L$ is labeled by transmissivity. End intervals may be padded to this pattern. The loss inside squeezing and unsqueezing has **not** been commuted through the squeeze.

For a state of one mode with mean at most $M$, including a reference, the trace norm cost of replacing loss of transmissivity $\eta$ by identity is at most $2\sqrt{2(1-\sqrt\eta)M}$. Purify and compare the vacuum-environment dilation to the input with vacuum. Their overlap is $\langle\eta^{n/2}\rangle\ge1-(1-\sqrt\eta)M$ and the squared vector difference is twice the overlap deficit. Telescope on ideal prefixes. This gives
$$
 \|F_j-I\|_\diamond\le 2\sqrt{2u}\,(2\sqrt{p-1}+\sqrt{5E})=:\Delta.
$$
This estimate uses only the energy of ideal inputs. No unconstrained small diamond norm for oscillator loss was assumed.

Independently choose a uniform Weyl at each outgoing letter, merging it into the finite matrix, and undo it in the next matrix immediately after reload. Readout absorbs the inverse. For fault-free endpoints this twirls $F_j$ exactly, as a channel on a prime alphabet. In a Weyl expansion of the Kraus operators the distinct characters eliminate all cross terms. The nonidentity probability is at most $\Delta/2$ by testing on a maximally entangled pair, whose Weyl images are orthogonal. The independent twirls work also with entangled circuit inputs.

To be precise about replacements at finite primitives, take the device model to apply the random output and input frames around the **actual** finite map, with the replacement coin and replacement map independent of these frames. This is a specification of the noisy dressed menu, with $v>0$ allowed. Then averaging factors over all intervals even conditional on all replacement choices. Charge the following wire noises to their source primitive. Distinct locations use disjoint random variables. Each is arbitrary on its own operands with probability at most $v+3\Delta/2$ and otherwise ideal. Preparation and destructive readout have no larger bound. The threshold is for the randomized channel averaged over private frame choices.

Let $\eta_c>0$ be the probabilistic threshold of the fixed polynomial gadgets, with preparations, idling and readout included. Choose $u,v>0$ with $v+3\Delta/2<\eta_c$. The finite circuit now satisfies exactly the stochastic hypothesis. The sparse histories give the intended decoded computation and the total weight of the remaining histories tends to zero with $h$ (`7). This bounds the total variation error for the whole output, independent of the chosen event. Together with synthesis this proves the asserted nonzero circuit threshold.

The application to the posted question depends on the distinction between a separate qubit code and an arbitrary joint change of oscillator coordinates. The broader motivation is discussed by [Gottesman](https://arxiv.org/pdf/2210.15844), pp. 9–10. The present result uses strong but local controls and has no efficiency advantage claim.
