# Can 2D local subsystem codes with a syndrome-only depolarizing threshold have unbounded kd²/n?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Is there a sequence of qubit subsystem stabilizer codes with $n\to\infty$ and $kd^2/n\to\infty$ under the following conditions? Embed all n qubits, including every auxiliary in the code, in the plane with uniformly bounded occupancy per unit disk. The Pauli gauge group $G$ has generators of uniformly bounded diameter and bounded incidence per site. Work modulo scalar phases, let $S=G\cap C(G)$ and use the dressed distance $\min\{\mathrm{wt}(P):P\in C(S)\setminus G\}$. Here $k\ge1$ counts logical qubits only.

The gauge subsystem starts in an arbitrary unknown state. Apply independent Pauli errors with probabilities $(1-p,p/3,p/3,p/3)$ to all n sites. The decoder knows the code and noise law but its only input about the error is the perfect syndrome of $S$. Require a $p_0>0$ such that for every fixed $0<p<p_0$ there are recoveries with $\Pr[R(s(E))E\in G]\to1$. This is simultaneous block success.

## Best known result

Bravyi, Section VIII, gives the direct $kd^2=O(n)$ obstruction when both gauge and stabilizer generators are geometrically local. Gauge locality alone is a different condition. Ideal recovery with preassigned gauge information, including wire constructions, does not address the syndrome-only requirement. We withdraw the proposed $\sqrt n$ stabilizer-weight necessity. Tiling growing augmented BBS blocks with bounded-weight classical parity checks can dilute maximum stabilizer weight relative to total $\sqrt n$ without changing the block ratio $kd^2/n$. No separate weight conjecture is posed.

For a weight-$w$ stabilizer the single-site anticommute probability on its support is $2p/3$, hence the marginal flip probability is $(1-(1-4p/3)^w)/2$. Near saturation of a marginal gives no decoding converse for the joint syndrome. The simplex example has 28 qubits before augmentation. The usual nearest-neighbor realization has $28+2(49-28)=70$ qubits, so its finite ratio becomes $48/70$.

## Why it matters

This formulation separates the cost of embedding a memory in a plane from side information about its gauge. It tests whether statistical decoding can exploit long stabilizers built out of local operations.

## How an answer can be checked

Give a family, prove all locality and parameter bounds, and bound the block failure probability in the stated model. A disproof must exclude every such family, including nonuniform codes and inefficient decoders. Fixed-gauge, circuit-noise and three-dimensional models are outside this question. The script checks small finite instances and marginal probabilities.

## Sources

- D. Bacon, *Operator quantum error-correcting subsystems for self-correcting quantum memories*, Phys. Rev. A **73**, 012340 (2006), https://doi.org/10.1103/PhysRevA.73.012340.
- S. Bravyi and B. Terhal, *A no-go theorem for a two-dimensional self-correcting quantum memory based on stabilizer codes*, New J. Phys. **11**, 043029 (2009), https://doi.org/10.1088/1367-2630/11/4/043029, https://arxiv.org/abs/0810.1983.
- H. Bombín, *Topological subsystem codes*, Phys. Rev. A **81**, 032301 (2010), https://doi.org/10.1103/PhysRevA.81.032301, https://arxiv.org/abs/0908.4246.
- S. Bravyi, D. Poulin, and B. Terhal, *Tradeoffs for Reliable Quantum Information Storage in 2D Systems*, Phys. Rev. Lett. **104**, 050503 (2010), https://doi.org/10.1103/PhysRevLett.104.050503, https://arxiv.org/abs/0909.5200.
- F. Pastawski, A. Kay, N. Schuch, and I. Cirac, *Limitations of passive protection of quantum information*, Quantum Inf. Comput. **10**, 580–618 (2010), https://doi.org/10.26421/QIC10.7-8-3.
- S. Bravyi, *Subsystem codes with spatially local generators*, Phys. Rev. A **83**, 012320 (2011), https://doi.org/10.1103/PhysRevA.83.012320, https://arxiv.org/abs/1008.1029.
- M. Suchara, S. Bravyi, and B. Terhal, *Constructions and noise threshold of topological subsystem codes*, J. Phys. A: Math. Theor. **44**, 155301 (2011), https://doi.org/10.1088/1751-8113/44/15/155301, https://arxiv.org/abs/1012.0425.
- T. J. Yoder, *Optimal quantum subsystem codes in two dimensions*, Phys. Rev. A **99**, 052333 (2019), https://doi.org/10.1103/PhysRevA.99.052333, https://arxiv.org/abs/1901.06319.
- M. Li and T. J. Yoder, *A Numerical Study of Bravyi-Bacon-Shor and Subsystem Hypergraph Product Codes* (2020), https://arxiv.org/abs/2002.06257.
- N. Baspin and A. Krishna, *Quantifying nonlocality: how outperforming local quantum codes is expensive*, Phys. Rev. Lett. **129**, 050505 (2022), https://doi.org/10.1103/PhysRevLett.129.050505, https://arxiv.org/abs/2109.10982.
- [Baspin and Williamson, Wire Codes](https://arxiv.org/abs/2410.10194).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
