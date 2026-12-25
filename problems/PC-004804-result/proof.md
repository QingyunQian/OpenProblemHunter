# Same-query removal of quantum PCP adaptivity and the sharp rejection factor

The measured-index quantum PCP model with one proof. I give a same-query affirmative answer and determine the sharp worst-case rejection factor up to arbitrarily small additive error for simulations preserving every zero-rejection witness.

There is a direct compiler with exactly $`R'=4^{1-q}R`$ for the rejection operator, using at most $`q`$ proof qubits. A second compiler achieves $`R'\succeq 2^{1-q}(R-\epsilon I)`$ with exact kernel inclusion. A pointer family proves that the limiting factor $`2^{1-q}`$ is optimal in this pointwise model.

## Statements

Use Definition 4 of Buhrman, Helsen and Weggemans with one proof. Fix the input. Write $`R`$ for the positive contraction giving the rejection probability by $`\operatorname{Tr} R\rho`$. For $`q\ge1`$ put $`d=2^{q-1}`$.

* A polynomial-time nonadaptive verifier on the same proof has rejection effect **exactly** $`R/d^2`$.
* For each $`0<\epsilon<1`$, another has $`\ker R\subseteq\ker R'`$ and

```math
R'\succeq (R-\epsilon I)/d .
```

The overhead is polynomial in the input size and $`1/\epsilon`$ at fixed $`q`$.
* The factor $`1/d`$ in the second statement cannot be increased in the limit $`\epsilon\downarrow0`$ using at most $`q`$ qubits, even with unbounded computation.

The first statement alone gives perfect completeness and soundness at most $`1-(1-s)/d^2`$. The second permits $`1-(1-s-\epsilon)/d`$. Neither requires an extra copy. In particular one does not have to know a numerical value of $`s`$ to obtain the affirmative answer.

Use the usual exact gate convention, for example Clifford + T with inverses and classical reversible gates. Measurements can be deferred by copying their results to fresh records. On a fixed forced query path all the original inter-query circuits can be applied directly to designated wires. Reflections used below are zero tests on initialized ancillas or sign flips on Boolean outputs. They are exact. Polynomial-size classical control and routing use reversible classical computations. One may use a library closed under the required exact controls. In the measured-address model one also has the option of routing data into fixed circuit slots by controlled swaps, keeping a failed-path bit. Nothing requires synthesis of a real rotation to infinite precision.

Distinct indices can be assumed as in Definition 4. Retain already accessed wires locally for repeated use. A path with fewer fresh accesses can be padded by ignoring fresh qubits after storing its decision, up to the minimum of the proof length and $`q`$. If this minimum is below $`q`$, the whole proof can just be read at once. The zero-query case requires no transformation.

## Direct compiler

Start the adaptive circuit but on each of the first $`q-1`$ fresh requests use half of a new normalized Bell pair. Store the other half untouched. Keep the measured indices. As soon as the **last index has been selected**, the tuple is complete. Only now obtain all $`q`$ indicated real qubits. On each of the first $`q-1`$, test the real qubit and its stored partner against the original Bell state. Accept on any failure. On success finish the adaptive computation using the real final qubit and its existing simulated workspace.

For a fixed prefix history with Kraus map $`K`$ on the first $`q-1`$ selected wires, the unnormalized dummy branch before linking is $`(K\otimes I)|\Phi_d\rangle`$ tensored with the real proof. The Bell bra between the reference halves and the selected real wires contracts this to

```math
\frac{1}{d}\sum_j K|j\rangle\langle j|\psi\rangle
=\frac{1}{d}K|\psi\rangle .
```

The remaining registers in this equation are spectators, including the last qubit, any external reference, and all unqueried proof qubits. This follows by expanding both normalized maximally entangled vectors in the same basis. There is no conjugation of the circuit. A fixed history selects a definite ordered subsystem, even when other histories select different subsystems.

Thus every completed rejecting history has its probability multiplied by $`d^{-2}`$. These are unnormalized branch weights, so the dummy sampling probabilities must not be multiplied in again. Summing and extending to mixed states proves the effect identity. This is an unconditional test. No promise about the probability of successful postselection is used.

## Sharper compiler

### Sampling and bounding the effect

Let $`u`$ denote the ordered tuple, including the last selected index but stopping before reading its wire. Write $`R_u`$ for the joint effect of selecting $`u`$ and eventually rejecting, extended by identities on untouched wires. Then $`R=\sum_u R_u`$. Let $`P_u`$ be the effect of selecting this tuple on its first $`q-1`$ wires alone. The dummy traversal above samples

```math
p_u=\operatorname{Tr}P_u/d,\qquad
0\preceq R_u\preceq P_u\otimes I\preceq d p_u I.
```

Only the **prefix** appears in the trace. Using the full rejecting trace would lose a factor two here.

For the sampled tuple use a fresh workspace to replay the original circuit coherently on the selected wires, recording all outcomes and testing the address sequence for equality to $`u`$. Always route according to $`u`$ in this replay. The good flag requires both matching and rejection. Wrong-address branches are orthogonal failures, so its effect is exactly $`R_u`$. This replay and its inverse need only the same set of qubits. To use a circuit convention with a single simultaneous address measurement, move all pre-query sample processing into the work register and measure the entire chosen tuple at once.

### Nearly linear lower bound up to a chosen scale

Suppose $`R_u\preceq D I`$. Thin the good event by an independent coherent dyadic coin with probability $`r`$. For any odd $`m`$ we can realize the following polynomial on each eigenvalue $`x`$ of $`R_u`$:

```math
f_m(rx)=\sin^2(m\arcsin\sqrt{rx}).
```

Indeed after coherent replay with the coin, the good and bad components of each input eigenvector are orthogonal with lengths $`\sqrt{rx}`$ and $`\sqrt{1-rx}`$. Good components for distinct orthogonal eigenvectors are mutually orthogonal, and so are bad components. Reflect about the good space and the image of the initialized input subspace for $`(m-1)/2`$ Grover iterations, rotating by twice the initial angle per iteration. Equivalently the second reflection uses replay, its inverse and an ancilla zero test. The endpoints follow by continuity. The polynomial vanishes at zero for **every** coin and iteration count.

Set $`z_m=\sin^2(\pi/(2m))`$. For $`0\le z\le z_m`$, $`f_m(z)\ge z/z_m`$. To see this, $`\sin(m\theta)/\sin\theta`$ is decreasing for $`0<\theta\le\pi/(2m)`$ since $`v\cot v`$ is decreasing there. Compare to the endpoint. Consequently if

```math
(1-\gamma)z_m/D\le r\le z_m/D\le1,
```

the replay rejects with effect at least $`(1-\gamma)R_u/D`$.

### Tolerating every sampling error

Let $`K_0`$ bound the number of tuples, for example the proof length to power $`q`$. Set $`\gamma=\epsilon/8`$ and $`\tau=\epsilon/(16dK_0)`$. Having sampled $`u`$, estimate $`p_u`$ by independent dummy runs to additive $`\tau`$, failure at most $`\gamma`$, using $`\lceil\log(2/\gamma)/(2\tau^2)\rceil`$ repetitions or any larger integer by Hoeffding. These use no proof wires. Take

```math
D=d(\widehat p_u+\tau).
```

Choose an odd $`m\ge 4/\sqrt{d\tau}`$ within two of that threshold. Thus $`z_m\le D`$ and $`z_m\ge 1/m^2`$. A dyadic coin meeting the displayed bounds is computable with polynomial precision and time. For instance approximate $`z_m/D`$ from below within $`\gamma/(4m^2 d(1+\tau))`$ by rational enclosures of sine and pi, then round down at the same or finer mesh. Implement the coin by Hadamards and comparing a binary integer to its numerator. The fixed parameters can be rational. Any error in the estimate still produces a legal test with zero effect on $`\ker R_u`$.

On the good estimation event $`dp_u\le D\le d(p_u+2\tau)`$. The bad event contributes a positive operator. Averaging gives

```math
R'\succeq\frac{(1-\gamma)^2}{d}
\sum_u\frac{p_u}{p_u+2\tau}R_u
\succeq \frac{(1-\gamma)^2}{d}(R-2\tau dK_0 I)
\succeq (R-\epsilon I)/d .
```

The middle inequality uses the prefix trace bound. Since every zero-rejection witness belongs to every branch kernel, completeness is exact even on the worst sampling record. With the reflection implementation it is also possible to uncompute the test on kernel inputs. No such recycling is needed here.

## Sharpness

Read $`q-1`$ address bits $`x`$, then one of $`d`$ data bits indexed by $`x`$, rejecting if that bit is one. For each address consider the basis witness with that address and a single one at data position $`x`$. It is rejected with certainty.

On any nonadaptive choice of at most $`q`$ qubits that omits that data bit, this witness is locally indistinguishable from a zero-rejection witness obtained by erasing the one. If an address bit is omitted, flip that address bit instead, keeping the data fixed. Again the comparison witness has zero rejection. A kernel-preserving simulation must therefore have zero rejection on the test witness on either kind of branch. Indeed the probabilities on the comparison witness are nonnegative and the choice of subset is independent of the proof.

The only contributing subsets contain the whole address and the addressed data bit. These choices are disjoint for distinct $`x`$. The sum of rejection probabilities on the $`d`$ test witnesses is at most one. This proves the claimed ceiling, and the elementary uniform guess of the address attains it on this example. It is a statement about pointwise simulation, separate from soundness amplification with a larger query budget.

## Context and sources

Buhrman, Helsen and Weggemans pose the exact-completeness question. [Tanaka](https://hexagonmath.org/pdf/2612.05989v1) already answers it affirmatively using sampled dummy paths and Jordan reflections. I use that work as prior art. The new results here are a direct contraction identity without estimation, keeping the last query live, and a sharp same-query retention theorem with a matching obstruction.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4804) · [arXiv 2403.04841](https://arxiv.org/abs/2403.04841) · [Source 2](https://hexagonmath.org/pdf/2612.05989v1)
