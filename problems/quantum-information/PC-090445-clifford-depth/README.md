# PC-90445 · Clifford encoding depth and distance bounds for CSS circuit constructions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial solution.** [The problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533) asks whether some asymptotically good CSS LDPC family admits a coherent encoder on its block qubits with both linear size and logarithmic depth. We prove a size–depth tradeoff for arbitrary Clifford encoders, locate a large set of necessary gates in any linear-size solution, and exclude a class of CSS constructions built from sparse, mutually compatible circuit equations. The general existence question remains open.

## I. Results for the actual Clifford circuit

**Depth.** Let $r$ be the positive root of $r^3=r^2+r+1$. A unitary Clifford encoder of an $[[n,k,d]]$ stabilizer code, $k>0$, on the block wires satisfies
$$
                   D\ge \log_r\!\left(d\sqrt{k/n}\right)
$$
even counting only layers of disjoint two-qubit gates and allowing arbitrary single-qubit Cliffords for free. For constant rate and linear distance this is about $1.137\log_2 n$ up to an additive constant. It improves the coefficient one obtained by doubling the support of a single Pauli. The [depth proof](depth.md) uses three formal symbols per wire and a maximum of six quadratic forms. Its base $r$ is sharp for that formal path estimate. The proof makes no claim that a physical encoder can attain it.

**Size near the depth bound.** The [first size–depth proof](saturation.md) uses the equality cases of the quadratic estimate. Combining the results below, for a family with $k,d=\Theta(n)$ and two-qubit gate count $G$ we obtain both implications
$$
 \begin{aligned}
      D\le\log_r n+O(1) &\quad\Longrightarrow\quad G=\Omega(n\log n),\\
      G=O(n) &\quad\Longrightarrow\quad D\ge\log_r n+\tfrac12\log_r\log n-O(1).
 \end{aligned}
$$
The [bidirectional proof](overlap.md) gives an unspecified positive coefficient by counting incidences on undirected paths where forward and backward Paulis anticommute. The displayed coefficient $1/2$ uses the [quartic inequality](power.md) with an [exact certificate](check_power.py). A [four-step cycle](port_limit.md) excludes every real exponent at least five for that single-wire inequality. The estimates still permit logarithmic depth with a larger leading constant. For the shortest derivation of the size–depth tradeoff, read [power.md](power.md) directly.

**Hadamard and controlled-NOT encoders.** For this gate set the stronger bound is $D\ge\log_\phi(d\sqrt{k/n})$ with $\phi=(1+\sqrt5)/2$, or about $1.4404\log_2 n+O(1)$ for a good family. This follows by transporting a pair of Pauli directions along each wire. More generally, at an arbitrary spreading Clifford gate a unique input Pauli at each port stays on one wire. To get within $O(1)$ layers of $\log_r n$ on a good family, there must be $\Omega(n\log n)$ occurrences on wire trajectories of **three consecutive gates using three different such directions**, after transporting their labels. The [frame analysis](frames.md) also gives a depth tradeoff in terms of this count in place of the total number of gates.

**Where logical information must pass.** Propagate an individual wire Pauli to the end and let its correction weight be the minimum physical weight with the same syndrome. At a gate where a single Pauli gives two nonidentity factors, consider the correction weights of the input Pauli and the two output factors, all propagated to the end. For a linear-size, constant-rate, linear-distance family there must be at least $k/2-o(n)$ two-qubit gates with a choice of input for which **all three** weights exceed $n/(\log n)^2$. The corresponding binary coefficient functionals have rank $2k-o(n)$ on logical Pauli inputs. This rank is already present in the first $D-\log_r n+O(\log\log n)$ layers.

Read [the threshold identities](thresholds.md), then [the three-symbol incidence proof](branching.md), then Sections 4–5 of [the depth proof](depth.md) for the location statement. The threshold identities also imply a superlinear size bound for encoders where the largest ratio of correction weights within a gate, after raising zeros to one, is $n^{o(1)}$. That ratio hypothesis is separate from the unrestricted depth and rank results.

**Cutting the actual gate graph.** The [wire-cut analysis](cuts.md) gives a necessary condition on every cut that leaves paths of at most $\epsilon\log_2 n$ gates and removes $O(n/\log\log n)$ segments, for fixed $0<\epsilon<1$. Such cuts exist in any hypothetical linear-size, logarithmic-depth solution. Propagating the individual cut Paulis through their original suffixes must give total minimum correction weight $\Omega(n^{2-\epsilon})$. On the syndromes of the short cut trajectories, any fixed linear correction must use weight at least $d-n^\epsilon$ on $2k-o(n)$ input columns, even though each has a separate correction of weight at most $n^\epsilon$. This quantifies an obstacle to transferring a sparse removal argument to arbitrary encoders.

## II. A restriction on CSS constructions using circuit equations

**Simultaneous correction.** Write the checks as $H_X^T=(A;J)$ in vertical blocks and $H_Z=[B\ C]$. Suppose $B$ is a triangular system of circuit equations, with all intermediate variables among its columns. Partition its off-diagonal entries into blocks $D_e$ from individual predecessor vertices to successor vertices. Assume
$$
 \operatorname{im}(D_e A)\subseteq\operatorname{im} C_{K_e},
 \qquad \sum_e(\|D_e\|_0+|K_e|)=O(N)
$$
for some sets $K_e$ of coordinates in the second register. Here $N$ counts physical qubits, $\|\cdot\|_0$ counts matrix entries equal to one, and $C_{K_e}$ restricts the columns. With bounded check weights and incidences and at least one logical qubit, the distance obeys

| Depth of the circuit equations | Distance upper bound |
|---|---|
| Arbitrary | $O(N/\log^*N)$ |
| $O(\log N)$ | $O(N/\log\log N)$ |
| Consecutive layers without skips, at any depth | $O(N/\log N)$ |

The [general proof](deletion.md) gives a fixed involution carrying the full $X$ normalizer of a modified system back to the original one. It corrects all removed blocks at once, even when the total number of removed entries exceeds the code distance. Only the number of occupied columns of each removed block must be below $d_Z$. For logarithmic depth we use the binary-label argument in [Section 4 of the circuit construction](quotient.md).

**Application.** The [circuit construction](quotient.md) applies this idea to two feedforward systems obeying $FA=AG$ with $A$ block diagonal. It describes a coherent implementation given a source encoder and proves the sublinear distance obstruction directly. Equation (3) of [the general proof](deletion.md) is automatic here. In a general CSS code, commutation alone does not give the local support condition, and intermediate wires of an arbitrary Clifford encoder need not be physical columns of its output checks.

**Two triangular pivots.** The [transfer argument](transfer.md) treats a separate model with geometrically shrinking downward layers and expanding upward layers. It excludes specified sparse cross terms, including an alternating construction, and gives a restriction on the product of the first downward steps.

## Prior work and verification

[Zhu, Lin, Zheng and Wang](https://arxiv.org/abs/2612.26879v1) obtain optimal logarithmic depth with $N(\log N)^{1/2+o(1)}$ gates. Earlier Physics Commons results [#4694](https://github.com/OpenRSI-Foundation/physics-commons/issues/4694), [#12289](https://github.com/OpenRSI-Foundation/physics-commons/issues/12289), [#12481](https://github.com/OpenRSI-Foundation/physics-commons/issues/12481) and [#12713](https://github.com/OpenRSI-Foundation/physics-commons/issues/12713) study inversion circuits and restrictions on Tanner-line factorizations. The results here use no group-algebra factorization assumption. They give necessary conditions and construction obstructions. They do not improve the general gate-count upper bound.

The [verification log](log.md) links all scripts and saved outputs. Run `python3 -B -Werror replay.py` with Python 3.10 or newer in this directory. The [dated activity record](trace/README.md) identifies the stages and scope of the AI-assisted work.
