# Derivation and Search Log — PC-90527 Part 2: Pure [[252, 224, 6]]_2 Stabilizer Code

This log records the mathematical derivations, computational experiments, dead ends, and final independent verifications carried out while attacking PC-90527 (`K(245, 5)` and `K(252, 6)`).

## 1. Baseline and Algebraic Framing

- **Starting intervals (from #3707 and accepted #4910):**
  - Part 1: $223 \le K(245, 5) \le 226$ (#4910 achieved pure $[[245, 223, 5]]_2$ via 7 length-35 orbits with 22 binary checks).
  - Part 2: $222 \le K(252, 6) \le 231$ (Zixuan He achieved $[[252, 222, 6]]_2$ via 4 length-63 orbits over $\mathbb{F}_{64}$ with 7 moments $r \in \{0, 1, 2, 3, 5, 21, 42\}$ totaling 30 binary checks; Grassl's table had $d \ge 5$ at $(252, 224)$ and $d \ge 4$ at $(252, 225..226)$).
- **Key algebraic observations:**
  - Any CSS code at $(252, 6)$ requires at least 15 X-checks and 15 Z-checks ($k \le 222$), so any $k \ge 223$ code must be genuinely non-CSS.
  - At $n = 256 = 4^4$, the extended narrow-sense $\mathbb{F}_4$-BCH code evaluating $\{1, x, x^2, x^3, x^4\}$ on $\mathbb{F}_{256}$ yields a pure $[[256, 230, 6]]_2$ code (13 $\mathbb{F}_4$-rows = 26 binary checks). However, any nonempty codeword in Rains's puncturing code $P(C)$ of an $\mathbb{F}_4$-linear distance-$d$ Hermitian self-orthogonal code must have weight at least $2d - 2$ (for $d = 6$, weight $\ge 10 > 4$), ruling out direct Rains puncturing from $n = 256$ down to $n = 252$.
  - On $n = 252 = 4 \times 63$, the $\mathbb{F}_4$-cyclotomic cosets modulo $63$ include nine Hermitian-dual pairs of size 3 plus three self-paired size-1 cosets ($C_0, C_{21}, C_{42}$) and two self-paired size-3 cosets ($C_7, C_{14}$). The four cosets $C_1, C_2, C_3, C_5$ (24 bits) are mutually Hermitian orthogonal ($-2\{C_1,C_2,C_3,C_5\} = \{C_{31}, C_{47}, C_{30}, C_{23}\}$ is disjoint) and supply five consecutive roots $\{1, 2, 3, 4, 5\}$, guaranteeing intra-orbit distance $\ge 6$ (and $\ge 7$ upon adding $C_0$).

## 2. Discovery of the Order-3 Frobenius Block Symmetry and [[252, 224, 6]]

- **Collision scaling analysis at $r = 28$ ($k = 224$):**
  - Dropping $M_{42}$ from the 30-bit family leaves $M_1, M_2, M_3, M_5, M_0, M_{21}$ (28 binary checks, 14 $\mathbb{F}_4$-rows).
  - Pilot runs with generic 4-orbit multipliers ($G = 63 \times 3 = 189$) gave zero weight-$\le 4$ collisions on 8 of 10 random trials and $29$ to $52$ weight-5 normalizer orbits (matching $W_5 / (2^{28} \cdot 189) \approx 38.8$, with survival probability $e^{-38.8} \approx 1.4 \times 10^{-17}$).
- **Automorphism boost ($G = 189 \to 567$):**
  - Because $4^3 \equiv 1 \pmod{63}$, every $\mathbb{F}_4$-cyclotomic coset modulo $63$ is closed under multiplication by $4$. Setting block 0 multipliers in $\mathbb{F}_4^*$ and coupling blocks $1, 2, 3$ via $v_{r, 2} = v_{r, 1}^4$, $v_{r, 3} = v_{r, 1}^{16}$ makes the stabilizer invariant under $\sigma: (0,j)\mapsto(0,4j)$, $(1,j)\mapsto(2,4j)$, $(2,j)\mapsto(3,4j)$, $(3,j)\mapsto(1,4j)$, tripling the automorphism order to $G = 567$.
  - Expected weight-5 orbits drop from $\approx 38.8$ to $\approx 12.9$ (after intra-orbit elimination, $\approx 11.8$, predicting $\sim 1.3 \times 10^5$ trials).
- **Search hit:**
  - A 64-thread C++17 search over Frobenius-3 parameters (fixing $v_{1,0} = v_{1,1} = 1$, $v_{0,0} = v_{21,0} = 1$ without loss of generality) found an exact zero-collision pure `[[252, 224, 6]]` code at trial $\approx 131{,}759$ (~37.9 seconds):
    - $e_{1, \cdot} = (0, 0, 0, 0)$
    - $e_{2, \cdot} = (42, 11, 44, 50)$
    - $e_{3, \cdot} = (21, 32, 2, 8)$
    - $e_{5, \cdot} = (21, 0, 0, 0)$
    - $e_{0, \cdot} = (0, 21, 21, 21)$
    - $e_{21, \cdot} = (0, 21, 21, 21)$
- **Exact logical witness and full spectrum:**
  - Found the explicit weight-6 logical witness $X_0 X_1 X_2 Y_{75} Z_{84} Z_{95}$ (commutes with all 28 checks, raises $\mathbb{F}_2$-rank from 28 to 29, also generating the companion `[[252, 223, 6]]` subcode).
  - Independent parallel Gray enumeration of all $2^{28} = 268{,}435{,}456$ stabilizers (0.07s on 64 threads) confirmed $A_0 = 1$, zero odd-weight stabilizers, $A_{154} = 756$ (first nonzero weight), $A_{252} = 6$, and exact 128-bit MacWilliams normalizer counts $(B_0, \dots, B_6) = (1, 0, 0, 0, 0, 0, 1{,}103{,}004)$.
  - Official pinned checker `cal527.py` passed both `stabilizers_252_224_6.json` (`k = 224`, `pure = true`, 285,391 stored wt-$\le 2$ syndromes, 71,158,500 streamed wt-3 checks) and `stabilizers_252_223_6.json` (`k = 223`, `pure = true`).

## 3. Additional Explorations Toward [[252, 225+, 6]] and [[245, 224+, 5]]

To test whether even stronger parameters were achievable, we investigated several additional high-symmetry algebraic families:

1. **Order-6 Frobenius-coupled quadruples on $4 \times 63$ at $r = 26$ ($k = 226$):**
   - Imposing the additional involution $\tau: (b, j, e) \mapsto (b, 8j, e^2)$ (requiring $v_{r,0} = 1$ and $v_{r,1} \in \mathbb{F}_8^*$) raises symmetry to $G = 1{,}134$ without characteristic-2 collapse. Across all 888 Hermitian self-orthogonal coset quadruples with single-orbit $d \ge 6$ ($247{,}752$ distinct codes tested exhaustively), $28{,}854$ achieved $d \ge 5$ and $0$ achieved $d \ge 6$ (minimum weight-5 hit count was 1,110, consistent with the Poisson lower tail of $\approx 25.9$ expected orbits).
   - Imposing Pauli conjugation $\tau_0: (b, j, e) \mapsto (b, j, e^2)$ with $v_{2,b} = v_{1,b}^2$ on $(C_1, C_2, C_3, C_6, C_0)$ collapses $M_2 = M_1^2$ and $M_6 = M_3^2$ on all-$X$ errors in characteristic 2, causing forced weight-4 collisions.
2. **Transitive $\operatorname{SL}(2, 8)$ codes on $252 = |\operatorname{SL}(2, 8)| / 2$ cosets ($G \ge 504$):**
   - Decomposed $\mathbb{F}_2[\operatorname{SL}(2, 8)/C_2]$ and $\mathbb{F}_4[\operatorname{SL}(2, 8)/C_2]$ via Frobenius reciprocity: 4 copies of the 8-dimensional Steinberg module $\operatorname{St}$, 2 copies of the 12-dimensional $V \otimes V^{(2)}$, and non-split extensions of the 6-dimensional $V$ by the trivial module $1$.
   - Over $\mathbb{F}_4$ at $r = 30$ ($k = 222$), combining an 8/9-dim Hermitian self-orthogonal Steinberg module with $c + \omega(a^2 + ac)$ produced multiple `[[252, 222, 6]]` codes (weaker than our $k = 224$).
   - Over $\mathbb{F}_2$ (genuinely non-$\mathbb{F}_4$-linear binary symplectic), exhaustive enumeration of all $11{,}475$ isotropic 3-Steinberg subspaces of $\operatorname{Sp}(8, \mathbb{F}_2)$ extended by $(1 \mid 0)$ and $(0 \mid 1)$ ($r = 26$) yielded 72 equivalent pure `[[252, 226, 5]]` codes (all with $B_5 = 27{,}216$) and $0$ codes with $d \ge 6$. Every other $\operatorname{SL}(2, 8)$ binary symplectic combination of rank $r \le 27$ has fiber rank $\le 7$ on the 4-element $U/H$-fibers, forcing weight-$\le 4$ normalizer words.
3. **Transitive $A_7$ codes on $252 = |A_7| / 10$ cosets of $D_{10}$:**
   - All Hermitian self-orthogonal $\mathbb{F}_4$-linear pair-indicator modules of $\mathbb{F}_4$-dimension $\le 15$ had minimum distance $d \le 4$.
4. **Part 1 $(245, 5)$ at $r \in \{20, 21\}$ ($k \in \{224, 225\}$):**
   - Proved a structural obstruction for abelian group codes in $\mathbb{F}_2[\mathbb{Z}/7 \times \mathbb{Z}/7 \times \mathbb{Z}/5]$: any code of rank $r < 24$ uses at most one 12-bit character $(a_0, b_0, c_0)$ ($c_0 \neq 0$), whose kernel on $\mathbb{Z}/7 \times \mathbb{Z}/7$ forces weight-4 rectangle normalizer words. Confirmed exhaustively across $117{,}383{,}168$ parameter sets.
   - Tested cyclic length-255 $\mathbb{F}_4$-linear codes of rank $r = 20$ (`C_1 + size-4 + size-2`): $0$ codes with $d \ge 5$.
   - Tested $7 \times 35$ binary symplectic constructions at $r = 21$ with order-6 Frobenius (exhaustive $22{,}113$ and $221{,}130$ sweeps: $0$ hits) and per-block Pauli-Frobenius $G = 105$ ($12 + 3 + 4 + 2$ bits: trace-zero condition $\operatorname{Tr}_{\mathbb{F}_{2^{12}}/\mathbb{F}_{16}}(\alpha) = 0$ leaves only $1{,}755$ distinct nonzero-$C_0$ orbits, below the volume threshold for $W_4 / (2^{21} \cdot 105) \approx 53.7$ orbits).

## 4. Final Verification Checklist

All final files in `problems/PC-090527-frobenius-four-orbits/` were independently verified on remote CPU compute and audited for zero leaks and exact `SHA256SUMS` integrity.
