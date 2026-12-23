# PC-90529 · Improved Two-Sided Bounds and Witnesses for 2-FT Color-Code Logical Zero Preparation

For the strict two-fault-tolerant fixed postselected logical $`|0\rangle_L`$ preparation model specified in [PC-90529 (#3752)](https://github.com/OpenRSI-Foundation/physics-commons/issues/3752) (unrestricted connectivity, arbitrary finite ancillas, reset/reuse, discards, and arbitrary deterministic XOR acceptance parity checks), we establish

$$
32 \le g_{17} \le 44, \qquad 36 \le g_{19} \le 56.
$$

This improves **three of the four endpoints** over the prior accepted bounds $`32 \le g_{17} \le 48`$ and $`35 \le g_{19} \le 68`$ of [#4916](https://github.com/OpenRSI-Foundation/physics-commons/issues/4916):

| Benchmark | `color17` ($`[[17,1,5]]`$) | `color19` ($`[[19,1,5]]`$) | Notes |
|---|---:|---:|---|
| Proposal #3752 baselines (Schmid–Wille / QArena #243) | $`\le 48`$ CX (7 meas, 79 locs) | $`\le 72`$ CX (10 meas, 111 locs) | Prior reference witnesses |
| #4703 | — | $`\le 71`$ CX | First `color19` improvement |
| #4916 | $`32 \le g_{17} \le 48`$ | $`35 \le g_{19} \le 68`$ (8 meas, 103 locs) | First lower bounds + 68-CX `color19` |
| **This work** | **$`32 \le g_{17} \le 44`$** (5 meas, 71 locs) | **$`36 \le g_{19} \le 56`$** (6 meas, 87 locs) | **-4 CX on `color17`; +1 lower & -12 CX upper on `color19`** |

Neither exact optimum is claimed. The open gap narrows from $`16`$ to $`12`$ CNOTs on `color17` (the first improvement below the 48-CNOT Schmid–Wille witness) and from $`33`$ to $`20`$ CNOTs on `color19`.

## Verified Upper Witnesses and Structural Mechanism

Both explicit witnesses, [color17.json](color17.json) (44 CNOTs) and [color19.json](color19.json) (56 CNOTs), are pure CSS circuits using only `RX`, `RZ`, `CX`, `MX`, and `MZ`, with single-bit deterministic acceptance equations `[{"bits": [i], "value": 0}]`.

A key structural discovery enabling both drops is **cross-basis ancilla routing** (`RX -> MZ` and `RZ -> MX` lifetimes) combined with full-circuit fusion of encoding and verification:

- **44-CNOT `color17` witness ([color17.json](color17.json))**: 22 qubits (17 data + 5 ancillas, no wire reuse required), 44 CNOTs (24 data–data, 17 data–ancilla, 3 ancilla–ancilla), 5 measurements, 71 total fault locations. Rather than preparing $`k = 8`$ data wires in `RX` and verifying with same-basis ancillas, the circuit initializes **7** data wires in `RX` (`[0, 1, 6, 7, 9, 15, 16]`) and 10 in `RZ`, while ancillas 18 and 21 run cross-basis `RX -> MZ` and ancilla 20 runs `RZ -> MX` (preserving $`|I_X| = 7 + 3 = 10 = k + |O_X| = 8 + 2`$).
- **56-CNOT `color19` witness ([color19.json](color19.json))**: 25 qubits (19 data + 6 ancillas, no wire reuse required), 56 CNOTs (21 data–data, 29 data–ancilla, 6 ancilla–ancilla), 6 measurements, 87 total fault locations. Similarly, **10** data wires start in `RX` (`[0, 3, 4, 7, 8, 12, 14, 15, 16, 17]`) and 9 in `RZ`, with ancilla 23 running `RX -> MZ` and ancillas 20 and 24 running `RZ -> MX` ($`|I_X| = 10 + 2 = 12 = k + |O_X| = 9 + 3`$).

Both circuits were found by an exact bitboard C++ algebraic optimizer that maintains $`P_Z M[:, I_X] = 0`$ identically under rank-1 (`1-for-1`, `1-del`, `2-for-1`) and rank-2 (`2-for-2`, `3-for-2`) global gate rewrites, Bell-pair `init_x` orientation flips (which unlock the cross-basis ancilla sectors), ancilla-pair drops/splits, and pure valid-manifold tunneling with early-exit cascading contractions. (Independently, a from-scratch fault-minimal noiseless encoder + mutually flagged stabilizer synthesizer reached 45 CNOTs on `color17` and 57 CNOTs on `color19`.) All correctness claims rest solely on deterministic verification of the final JSON files, independent of the search heuristics.

## Reproduction and Exhaustive Verification

Save the [pinned verifier from #3752](https://github.com/OpenRSI-Foundation/physics-commons/issues/3752) (`verify.py` at commit `647f6f7c78fbe9cbbbd0ade3d1d87a93cfe3ec96`) as `cal529.py`. With Python 3.12 and assertions enabled (never pass `-O`), run:

```sh
python3 cal529.py --code color17 --check-json color17.json
python3 cal529.py --code color19 --check-json color19.json
python3 verify.py
```

The official pinned checker `cal529.py` returns `CANDIDATE ACCEPTED` for both circuits:
- `color17.json`: `qubits=22`, `ancillas=5`, `cx=44`, `locations=71`, `measurements=5`, `a1=6`, `a3=0`, `a15=148`, `pair_pattern_checks=5189`.
- `color19.json`: `qubits=25`, `ancillas=6`, `cx=56`, `locations=87`, `measurements=6`, `a1=12`, `a3=0`, `a15=176`, `pair_pattern_checks=7356`.

Our independent from-scratch verifier [verify.py](verify.py) (standard library only) re-checks the CSS code distances ($`d_X = d_Z = 5`$), validates wire liveness and accept-equation syntax, runs a full affine-sign stabilizer simulation, checks direct ungrouped membership in the explicit $`n`$-bit coset weight balls $`\operatorname{row}(H_X) + B_s`$ and $`\ker(H_X) + B_s`$ across all single faults and all distinct-location double faults with full multiplicity, and exhaustively verifies all finite combinatorial lemmas used in the lower bounds below. Exact output is recorded in [verification_output.txt](verification_output.txt):

| Witness | CX | Qubits (Anc) | Locations | Single faults (accepted) | Distinct-location pairs (accepted) | Violations |
|---|---:|---:|---:|---:|---:|---:|
| [color17.json](color17.json) | **44** | 22 (5) | 71 | 687 (154) | 231,021 (23,584) | **0** |
| [color19.json](color19.json) | **56** | 25 (6) | 87 | 871 (188) | 373,005 (29,475) | **0** |

## Analytic Proof of the Improved Lower Bound $`g_{19} \ge 36`$

We start from the unrestricted X-basis formal-relation reduction of [#4916](https://github.com/OpenRSI-Foundation/physics-commons/issues/4916) (valid for arbitrary finite ancillas, reuse, discards, and nondeterministic ideal records). Let $`S = \operatorname{row}(H_X)`$ ($`k = \dim S = 9`$, $`n = 19`$) and let $`T \subset S`$ be the span of weight-4 words in $`S`$. Unrolling each wire lifetime and assigning every segment its linear X-label in $`(\mathbb{F}_2^{19}/S) \oplus V^*`$, every CX yields a formal relation $`[x] + [y] + [x+y]`$ (with $`[0] = 0`$). Increasing the number of nonzero wires requires at least $`k = 9`$ trivial-relation gates; the remaining nontrivial relations partition into $`M = n + e`$ **mixed** gates (one data unit $`E_i = (e_i + S, 0)`$ and two labels of a common nonzero color $`h \in V^* \setminus \{0\}`$) and $`L`$ **lines** (three distinct nonzero colors summing to zero). Thus

$$
g_{19} \ge k + n + e + L = 28 + e + L, \qquad e \ge 0.
$$

Let $`K`$ be the $`\mathbb{F}_2`$-vector space of selections of nontrivial relations canceling every individual colored symbol, let $`d : K \to S`$ be the residual data mask (which is surjective onto $`S`$), let $`\pi : K \to P \subseteq \mathbb{F}_2^L`$ be the projection onto the $`L`$ line positions (every $`w \in P`$ has even incidence on every color), and let $`K_0 = \ker \pi`$. For each color $`h`$, the mixed-gate edges of color $`h`$ lie in a complete bipartite graph on the two parities modulo $`S`$ (by the 2-fault X condition), so every closed walk lies in $`T`$ (every bipartite cycle decomposes into 4-cycles, each of weight $`\le 4`$ in $`S`$), and for line degree $`2a`$ at color $`h`$, the mixed-gate data mask $`d_h`$ has a representative $`r_h \equiv d_h \pmod T`$ of weight at most $`2a`$. Consequently, $`\varphi : P \to S/T`$ defined by $`\varphi(\pi(x)) = d(x) + T`$ is well-defined and surjective, and $`d(K_0) \subseteq T`$.

Recall the block decomposition of `color19` (verified directly in [verify.py](verify.py)):

$$
B_1 = \{(0,2),(1,3),(4,6)\}, \qquad B_2 = \{(5,8),(15,18),(16,17)\}, \qquad B_3 = \{(9,10),(11,14),(12,13)\},
$$

with site $`7`$ separate. Then $`T = T_1 \oplus T_2 \oplus T_3`$ ($`\dim T_b = 2`$, $`\dim T = 6`$), where $`T_b`$ consists of the even unions of the three pairs of $`B_b`$. Every word of $`S`$ has equal parity across the three pairs within each block $`B_b`$; these three bits identify $`S/T \cong \mathbb{F}_2^3`$. Every word of $`S`$ of weight $`\le 6`$ has at most one quotient bit set.

In [#4916](https://github.com/OpenRSI-Foundation/physics-commons/issues/4916), it was shown that $`L \ge 6`$ (for $`L \le 5`$, $`\dim P \ge 3`$ forces codimension $`\le 1`$ in the even subspace of $`\mathbb{F}_2^L`$, hence $`P`$ is generated by pairs within $`\le 2`$ classes of positions, which span at most 2 dimensions in $`\mathbb{F}_2^3`$) and that $`(L, e) = (6, 0)`$ is impossible, giving $`g_{19} \ge 35`$.

To prove **$`g_{19} \ge 36`$**, we rule out both remaining cases with $`e + L = 7`$: namely **$`(L, e) = (6, 1)`$** and **$`(L, e) = (7, 0)`$**.

### Three Structural Lemmas

1. **Lemma 1 (Pair-span codimension bound).** Let $`E_\ell \subset \mathbb{F}_2^\ell`$ be the $`(\ell - 1)`$-dimensional even-weight subspace, and let $`P \subseteq E_\ell`$ have codimension $`2`$ in $`E_\ell`$ (i.e. $`\dim P = \ell - 3`$). Let $`P_2 = \operatorname{span}\{p \in P : \operatorname{wt}(p) = 2\}`$. Then $`\dim P_2 \ge \ell - 4`$.
   *Proof.* $`P`$ is cut out inside $`E_\ell`$ by two linear functionals $`u, v \in \mathbb{F}_2^\ell`$. The map $`i \mapsto (u_i, v_i) \in \mathbb{F}_2^2`$ partitions the $`\ell`$ coordinates into $`r \le 4`$ nonempty classes of sizes $`c_1, \dots, c_r`$ ($`\sum c_j = \ell`$). Any two coordinates in the same class form a weight-2 pair in $`P`$, and the pairs within class $`j`$ span a $`(c_j - 1)`$-dimensional subspace on disjoint coordinates. Hence $`\dim P_2 \ge \sum_{j=1}^r (c_j - 1) = \ell - r \ge \ell - 4`$. $`\square`$
   *(Also verified directly in [verify.py](verify.py) across all 155 subspaces for $`\ell = 6`$ and all 651 subspaces for $`\ell = 7`$.)*

2. **Lemma 2 (Monochromatic blocks annihilate weight-2 pairs).** Call a block $`B_b`$ *monochromatic* if every mixed gate touching any of the 6 sites of $`B_b`$ has the same color $`h_b`$. For any weight-2 pair $`p \in P`$, the $`b`$-th quotient bit of $`\varphi(p)`$ is $`0`$ for every monochromatic block $`B_b`$. Consequently, if at least two blocks are monochromatic, then $`\dim \varphi(P_2) \le 1`$; if all three are monochromatic, then $`\varphi(P_2) = \{0\}`$.
   *Proof.* By even color incidence, a weight-2 pair $`p \in P`$ uses two lines on the same color triple, so every color $`h`$ has line degree $`\le 2`$ in $`p`$ and thus $`d_h \equiv r_h \pmod T`$ for some mask $`r_h`$ of weight $`\le 2`$. Because every word of $`T`$ is a union of complete pairs, congruence modulo $`T`$ preserves the parity on every pair of every block. If $`B_b`$ is monochromatic of color $`h_b`$, then $`d|_{B_b} = d_{h_b}|_{B_b}`$ has the same pair parities on $`B_b`$ as $`r_{h_b}`$. Since $`\operatorname{wt}(r_{h_b}) \le 2`$, $`r_{h_b}`$ can intersect at most two of the three disjoint pairs of $`B_b`$, so all three pair parities on $`B_b`$ cannot simultaneously be odd. Hence $`\varphi(p)_b = 0`$. Linearity extends this to all of $`P_2`$. $`\square`$

3. **Lemma 3 (Monochromaticity from $`d(K_0)`$).** Let $`K_T = d^{-1}(T) \subseteq K`$. Since $`d : K \to S`$ is onto and $`K_0 = \ker(\pi|_{K_T})`$ maps into $`T`$ with $`\pi(K_T) = \ker \varphi`$, we have $`\operatorname{codim}_T(d(K_0)) \le \dim \ker \varphi = \dim P - 3`$.
   - If $`e = 0`$ and $`\dim \ker \varphi = 0`$, then $`d(K_0) = T`$ and **all three blocks** are monochromatic; furthermore, for each block $`B_b`$, all 6 mixed gates of $`B_b`$ lie in a **single connected component** $`C^*_b`$ of the mixed-gate graph of color $`h_b`$.
   - If $`e = 0`$ and $`\dim \ker \varphi = 1`$, then $`\dim d(K_0) \ge 5`$ and **at least two blocks** are monochromatic.
   - If $`e = 1`$ and $`\dim \ker \varphi = 0`$, then $`d(K_0) = T`$ and **at least two blocks** are monochromatic.

   *Proof.* For any $`x \in K_0`$, each color $`h`$ independently cancels its colored symbols via mixed gates of color $`h`$, giving $`d_h \in T`$ and $`d(x) = \sum_h d_h`$.
   - When $`e = 0`$, each site has a unique color, so the supports of $`d_h`$ are pairwise disjoint and $`d(K_0)`$ lies inside the direct sum of the color-shortened subspaces of $`T_1, T_2, T_3`$. Within any block $`B_b`$, any two distinct nonzero (weight-4) words of $`T_b`$ cover all 6 sites of $`B_b`$. Thus if $`B_b`$ is not monochromatic, at most one color part can hold $`\ge 4`$ sites of $`B_b`$ and any proper subset of $`B_b`$ supports at most one nonzero word of $`T_b`$, so the color-shortened dimension on $`B_b`$ is $`\le 1`$. If $`\dim d(K_0) = 6`$, all three blocks must have dimension 2 (all monochromatic). Moreover, each weight-4 word of $`T_b`$ is realized by a 4-edge Eulerian subgraph of color $`h_b`$'s mixed-gate graph; no 2-cycle of distinct sites can exist since $`S`$ has distance 4, so each weight-4 word of $`T_b`$ forms a single 4-cycle. Two distinct weight-4 words of $`T_b`$ share a pair (2 edges), placing all 6 mixed gates of $`B_b`$ in a single connected component $`C^*_b`$. If $`\dim d(K_0) \ge 5`$, at most one block can have shortened dimension $`\le 1`$, so at least two blocks are monochromatic.
   - When $`e = 1`$ and $`d(K_0) = T`$, at most one site $`s^*`$ has two mixed gates (all other 18 sites have a unique color). Every word of $`T`$ avoids site $`7`$, and for every site $`s^*`$ in a block $`B_b`$ with pair partner $`p^*`$, every word of $`T`$ containing $`s^*`$ also contains $`p^*`$. Since $`p^*`$ has only one mixed gate (say of color $`h_1`$), no color $`h \neq h_1`$ can form a word $`d_h \in T`$ containing $`s^*`$. Hence any extra mixed gate $`g^*`$ of color $`h^* \neq h_1`$ (or on site $`7`$) never participates with odd multiplicity in any $`d_h`$ for $`x \in K_0`$. Deleting $`g^*`$ preserves $`d(K_0) = T`$ with one mixed gate per site, forcing all three blocks monochromatic on the remaining 19 mixed gates; restoring the single gate $`g^*`$ affects at most one block, leaving at least two blocks purely monochromatic. $`\square`$

### Ruling Out $`(L, e) = (6, 1)`$

For $`L = 6`$, $`\dim P \ge 4`$ has codimension $`\le 1`$ in $`E_6`$ and is generated by pairs in $`\le 2`$ classes of positions, which cannot surject onto $`\mathbb{F}_2^3`$. Thus $`\dim P = 3`$, $`\dim \ker \varphi = 0`$ ($`\varphi`$ is injective), and by Lemma 3 ($`e = 1`$) at least two blocks are monochromatic. Lemma 2 gives $`\dim \varphi(P_2) \le 1`$, whereas Lemma 1 ($`\ell = 6`$) gives $`\dim P_2 \ge 6 - 4 = 2`$, contradicting injectivity of $`\varphi`$.

### Ruling Out $`(L, e) = (7, 0)`$

For $`L = 7`$, $`\dim P \ge 5`$ has codimension $`\le 1`$ in $`E_7`$, giving $`\le 2`$ pair-classes and $`\dim \varphi(P) \le 2 < 3`$, impossible. Hence $`\dim P \in \{3, 4\}`$.

- **Subcase $`\dim P = 4`$:** Here $`\dim \ker \varphi = 1`$. By Lemma 3 ($`e = 0`$), at least two blocks are monochromatic, so Lemma 2 gives $`\dim \varphi(P_2) \le 1`$. Yet Lemma 1 ($`\ell = 7`$) gives $`\dim P_2 \ge 7 - 4 = 3`$, forcing $`\dim \ker \varphi \ge \dim \ker(\varphi|_{P_2}) \ge 3 - 1 = 2`$, contradicting $`\dim \ker \varphi = 1`$.
- **Subcase $`\dim P = 3`$:** Here $`\varphi : P \to \mathbb{F}_2^3`$ is bijective ($`\dim \ker \varphi = 0`$). By Lemma 3 ($`e = 0`$), all three blocks $`B_1, B_2, B_3`$ are purely monochromatic (with colors $`h_1, h_2, h_3`$), and for each $`b \in \{1, 2, 3\}`$ all 6 mixed gates of $`B_b`$ lie in a single connected component $`C^*_b`$ of color $`h_b`$'s mixed-gate graph. By Lemma 2 and injectivity of $`\varphi`$, **$`P`$ contains no weight-2 words**.

  Every 3-dimensional even subspace of $`\mathbb{F}_2^7`$ with no weight-2 words is a $`[7, 3, 4]`$ simplex code (all 7 nonzero words have weight 4; verified exhaustively across all 1,395 3-dimensional subspaces of $`E_7`$ in [verify.py](verify.py), giving exactly 30 simplex codes).

  1. The three block colors $`h_1, h_2, h_3`$ must be **pairwise distinct**. Indeed, if $`h_1 = h_2`$, then in any weight-4 word $`w \in P`$ color $`h_1`$ has line degree $`\le 4`$, so $`d_{h_1}`$ has a representative $`r_{h_1} \equiv d_{h_1} \pmod T`$ of weight $`\le 4`$. Because $`B_1`$ and $`B_2`$ are monochromatic of color $`h_1`$ and consist of 6 pairwise disjoint pairs, setting both quotient bits $`\varphi(w)_1 = \varphi(w)_2 = 1`$ requires $`r_{h_1}`$ to intersect all 6 disjoint pairs (weight $`\ge 6 > 4`$), impossible. Thus no word of $`P`$ can map to $`(1, 1, 0)`$ or $`(1, 1, 1)`$, contradicting surjectivity of $`\varphi`$.
  2. For each $`b \in \{1, 2, 3\}`$, let $`S_b \subseteq \{0, \dots, 6\}`$ be the set of line positions whose line contains color $`h_b`$ with endpoint in the connected component $`C^*_b`$. Take any weight-4 word $`w \in P`$ (realized by $`x \in K`$). Since no mixed gate of $`B_b`$ lies outside $`C^*_b`$, the mask $`d_{h_b}|_{B_b}`$ equals the restriction to $`B_b`$ of the selected mixed edges inside $`C^*_b`$, which have odd degree at exactly the $`|w \cap S_b|`$ endpoints of $`w`$ in $`C^*_b`$ (an even number, since a line uses three distinct colors). If $`|w \cap S_b| \le 2`$, then closing those $`\le 2`$ endpoints by a path of length $`\le 2`$ in the complete bipartite graph of color $`h_b`$ shows $`d_{h_b}|_{B_b}`$ agrees on all pair parities of $`B_b`$ with a mask of weight $`\le 2`$, forcing $`\varphi(w)_b = 0`$. Therefore $`\varphi(w)_b = 1`$ implies $`w \subseteq S_b`$.
  3. Because $`\varphi : P \to \mathbb{F}_2^3`$ is bijective, exactly **4** distinct nonzero (weight-4) codewords of $`P`$ satisfy $`\varphi(w)_b = 1`$, and all 4 must lie inside $`S_b`$. In the $`[7, 3, 4]`$ simplex code, the complements of the 7 weight-4 codewords are the 7 lines of the Fano plane, where every coordinate lies on only 3 lines; hence any 4 distinct weight-4 codewords cover all 7 coordinates (verified in [verify.py](verify.py)). Therefore $`S_1 = S_2 = S_3 = \{0, 1, 2, 3, 4, 5, 6\}`$.

  Since $`h_1, h_2, h_3`$ are three distinct colors and $`S_1 = S_2 = S_3 = \{0, \dots, 6\}`$, all 7 lines lie on the single color triple $`\{h_1, h_2, h_3\}`$ with all 7 endpoints of each $`h_b`$ inside the single connected component $`C^*_b`$ of color $`h_b`$'s mixed-gate graph. Consequently, for any pair of positions $`\{i, j\}`$, the two line relations $`L_i + L_j`$ can be closed by actual mixed-gate paths within $`C^*_1, C^*_2, C^*_3`$, yielding an element of $`K`$ projecting to the weight-2 pair $`\{i, j\} \in P`$. This contradicts the absence of weight-2 words in $`P`$.

Therefore $`e + L \ge 8`$, proving **$`g_{19} \ge 28 + 8 = 36`$**. $`\blacksquare`$

*(For `color17`, the same X-relation reduction of #4916 yields $`g_{17} \ge 32`$; the finite code properties are re-verified in [verify.py](verify.py).)*

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party reference circuits and problem definitions retain their original terms.
