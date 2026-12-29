# Per-generator noise control and a fixed-qubit obstruction in a growing holographic code

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006854/) · [Proof](proof.md) · [Checks](checks.md) · [Work log](log.md) · [Selected records](trace/README.md)

**Partial result.** Density holds at each radius on a growing register, with changing logical actions and growing word lengths. Section 10 rules out uniform noise-preserving universality on fixed old inputs by the spread bound and gives a lower bound even for approximation.

**Construction.** One fixed assignment of stabilizer tensors on the right-angled pentagon tiling gives a family with all of the following properties at every complete layer after initialization.

|Property|Guarantee|
|---|---|
|Logical inputs|All interior inputs are free and remain protected, with no gauge qubits.|
|Storage|The entire register has vanishing decoded error for local stochastic boundary noise $p<1/1575$.|
|Disjointness|$D<14$ in the distinct-representative definition.|
|Universality|Six code-preserving unitaries generate a projectively dense group at each radius.|
|Physical propagation|Per call the output rate is at most $\sqrt{2p}$ before recovery for input faults, or $\sqrt{4p}$ in the joint location model of §8, at sufficiently small $p$.|

[Denis Titov, #7881](https://github.com/OpenRSI-Foundation/physics-commons/issues/7881) answered the first question and excluded universality for his family. The open existential question asks whether *some* family can have all three properties. This construction uses Titov's tiling and [Yueheng Shi's intermediate encodings, #11041](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041). The geometric schedule, deterministic introduction of each new input, and the use of a high-distance slot to bound $D$ are central to the extension.

## Reading the proof

1. Sections 2–3 describe a path that can do a logical Hadamard and also passes through a code with a linear-distance inner encoding.
2. Sections 4–5 place an interval of this path on disjoint physical wires. At each expansion there is an entire occupied level of the path. A new input is introduced directly into its intended encoding by a Clifford operation on a complete layer. No postselection is used.
3. Sections 6–7 prove the uniform threshold and the packing bound. Section 8 uses two alternating matchings, a transposition, a change of frame, a phase and a CNOT to generate the logical group. Sections 9–10 state the scope and prove the obstruction.

The number of logical qubits grows and compilation can use a growing number of calls. The tensors are site dependent. The construction uses wires within a layer and many fixed spectator qubits. It requires neither identical tensors nor an isometry at each individual tile. The entire layer is isometric. Boundary gates can couple distant wires. Recovery is ideal. No efficient search, practical rate or noisy-recovery threshold is claimed.

The proof is analytic. Run the finite checks in this directory with standard Python 3.10 or later on a CPU.

    python3 -IB -Werror verify.py

See [verified.txt](verified.txt) for expected output. The checks exercise examples and the phases of the deterministic injection. They do not certify the unlimited sequence of radii.
