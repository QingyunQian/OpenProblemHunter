# A pure [[252, 224, 6]] binary stabilizer code from four Frobenius-coupled orbits

For [PC-90527](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90527), Part 2 (determining $`K(252, 6)`$), we establish

$$
224 \le K(252, 6) \le 231.
$$

The constructive lower bound $`K(252, 6) \ge 224`$ is the contribution here, advancing Part 2 of PC-90527 for the first time and surpassing the first constructive milestone $k \ge 223$ by an additional logical qubit. The upper bound $`K(252, 6) \le 231`$ is from [proposal #3707](https://github.com/OpenRSI-Foundation/physics-commons/issues/3707). The prior published record at $`(252, 6)`$ was Zixuan He's explicit $`[[252, 222, 6]]`$ stabilizer code (30 binary checks over $`\mathbb{F}_{64}`$, [DOI 10.5281/zenodo.24777146](https://api.datacite.org/dois/10.5281/zenodo.24777146)), which itself improved on Girard's $k = 220$ and [Grassl's code table](https://www.codetables.de/QECC/QECC.php?q=4&n=252&k=224) (where the prior lower bound at $n = 252, k = 224$ was $`d = 5`$). Our construction eliminates the $`M_{42}`$ moment altogether and achieves distance $6$ using only **28 binary checks** ($`14`$ $`\mathbb{F}_4`$-linear checks), saving two checks over $`[[252, 222, 6]]`$. Adjoining our explicit weight-6 logical witness immediately gives a companion $`[[252, 223, 6]]`$ stabilizer code as well. [Our earlier #4704](https://github.com/OpenRSI-Foundation/physics-commons/issues/4704) established support restrictions at the upper endpoints, and [our earlier #4910](https://github.com/OpenRSI-Foundation/physics-commons/issues/4910) improved Part 1 to $`223 \le K(245, 5) \le 226`$. The exact optima $`K(245, 5)`$ and $`K(252, 6)`$ remain open.

## Certificate

Work in the finite field $`\mathbb{F}_{64} = \mathbb{F}_2[a]/(a^6 + a + 1)`$, where $a$ is primitive of multiplicative order $63$ and $\omega := a^{21}$ (integer label $59$ in the polynomial basis $1, a, \dots, a^5$, where $`\sum_{\ell=0}^5 \epsilon_\ell 2^\ell \leftrightarrow \sum_{\ell=0}^5 \epsilon_\ell a^\ell`$) satisfies $\omega^2 + \omega + 1 = 0$ with $\omega^2 = a^{42}$ (integer label $`58`$).

Index the $n = 252$ physical qubits by $q = 63 b + j$ for $b \in \{0, 1, 2, 3\}$ and $j \in \{0, 1, \dots, 62\}$. Identify single-qubit phase-free Paulis $`(I, X, Z, Y)`$ with $`(0, 1, \omega, \omega^2) \in \mathbb{F}_4 \subset \mathbb{F}_{64}`$. For a Pauli error word with $`\mathbb{F}_4`$ labels $`e_{b, j}`$, define six $`\mathbb{F}_4`$-linear moments

$$
M_r(e) = \sum_{b=0}^{3} \sum_{j=0}^{62} e_{b, j} \, v_{r, b} \, a^{r j}, \qquad r \in \{1, 2, 3, 5, 0, 21\},
$$

with block multipliers $`v_{r, b} = a^{e_{r, b}}`$ given by:

| Moment $r$ | Exponents $`(e_{r,0}, e_{r,1}, e_{r,2}, e_{r,3}) \bmod 63`$ | Integer labels $`(v_{r,0}, v_{r,1}, v_{r,2}, v_{r,3})`$ | Binary bits |
|---:|:---:|:---:|---:|
| $1$ | $`(0,\; 0,\; 0,\; 0)`$ | $`(1,\; 1,\; 1,\; 1)`$ | $6$ |
| $2$ | $`(42,\; 11,\; 44,\; 50)`$ | $`(58,\; 35,\; 45,\; 52)`$ | $6$ |
| $3$ | $`(21,\; 32,\; 2,\; 8)`$ | $`(59,\; 9,\; 4,\; 12)`$ | $6$ |
| $5$ | $`(21,\; 0,\; 0,\; 0)`$ | $`(59,\; 1,\; 1,\; 1)`$ | $6$ |
| $0$ | $`(0,\; 21,\; 21,\; 21)`$ | $`(1,\; 59,\; 59,\; 59)`$ | $2$ |
| $21$ | $`(0,\; 21,\; 21,\; 21)`$ | $`(1,\; 59,\; 59,\; 59)`$ | $2$ |

Notice the entire certificate is specified by just **two non-$`\mathbb{F}_4^*`$ exponents** $`(11, 32)`$ together with their Frobenius conjugates $4 \cdot 11 \equiv 44$, $16 \cdot 11 \equiv 50$, $4 \cdot 32 \equiv 2$, and $16 \cdot 32 \equiv 8 \pmod{63}$:

$$
v_{r, 0} \in \mathbb{F}_4^*, \qquad v_{r, 2} = v_{r, 1}^4, \qquad v_{r, 3} = v_{r, 1}^{16} \qquad \text{for every } r \in \{1, 2, 3, 5, 0, 21\}.
$$

Expand $`M_1, M_2, M_3, M_5 \in \mathbb{F}_{64}`$ in the $`\mathbb{F}_2`$-basis $`(1, a, a^2, a^3, a^4, a^5)`$ (24 bits) and $`M_0, M_{21} \in \mathbb{F}_4`$ in the $`\mathbb{F}_2`$-basis $`(1, \omega)`$ (4 bits), obtaining a 28-bit binary syndrome. Each bit position defines a Pauli stabilizer generator: on qubit $q$, the bit of the $`X_q`$-syndrome gives the generator's $`Z`$-bit, and the bit of the $`Z_q`$-syndrome gives the generator's $`X`$-bit.

## Algebraic proofs of isotropy and symmetry

1. **Hermitian self-orthogonality (pairwise commutation):**
   Over $`\mathbb{F}_4`$, the 14 $`\mathbb{F}_4`$-rows correspond to the $`\mathbb{F}_4`$-cyclotomic cosets modulo $63$:
   $`C_1 = \{1, 4, 16\}`$, $`C_2 = \{2, 8, 32\}`$, $`C_3 = \{3, 12, 48\}`$, $`C_5 = \{5, 20, 17\}`$, $`C_0 = \{0\}`$, and $`C_{21} = \{21\}`$.
   Under the Hermitian dual map $c \mapsto -2c \pmod{63}$:
   - $`-2 C_1 = C_{31}`$, $`-2 C_2 = C_{47}`$, $`-2 C_3 = C_{30}`$, and $`-2 C_5 = C_{23}`$ are pairwise disjoint from $`C_1 \cup C_2 \cup C_3 \cup C_5 \cup C_0 \cup C_{21}`$. Hence every Hermitian inner product involving $`M_1, M_2, M_3, M_5`$ vanishes identically on every single orbit of length $63$.
   - The size-1 cosets $`C_0 = \{0\}`$ and $`C_{21} = \{21\}`$ satisfy $-2 \cdot 0 \equiv 0$, $-2 \cdot 21 \equiv 21$, and $-2 \cdot 0 \not\equiv 21 \pmod{63}$, so $`M_0 \perp_H M_{21}`$. Each is Hermitian self-orthogonal across the four orbits because $`v_{r, b} \in \mathbb{F}_4^*`$ satisfies $`v_{r, b} v_{r, b}^2 = v_{r, b}^3 = 1`$, whence $`\sum_{b=0}^3 \sum_{j=0}^{62} v_{r, b}^3 a^{3 r j} = 63 \sum_{b=0}^3 1 = 252 \equiv 0 \pmod 2`$.
   Therefore the 14-dimensional $`\mathbb{F}_4`$-code is Hermitian self-orthogonal, so all 28 binary stabilizer generators pairwise commute. Linear independence (rank 28 over $`\mathbb{F}_2`$) yields $k = 252 - 28 = 224$ logical qubits.

2. **Exact order-567 automorphism group:**
   The stabilizer subspace $S$ is preserved by three commuting symmetries:
   - Cyclic shift $`(b, j) \mapsto (b, j + 1 \bmod 63)`$ (order $`63`$), multiplying $`M_r`$ by $a^r$.
   - Global $`\mathbb{F}_4^*`$-scaling $`e_{b, j} \mapsto \omega e_{b, j}`$ ($`X \to Z \to Y \to X`$, order $`3`$), multiplying every $`M_r`$ by $\omega$.
   - Order-3 Frobenius block permutation $`\sigma: (0, j) \mapsto (0, 4j),\; (1, j) \mapsto (2, 4j),\; (2, j) \mapsto (3, 4j),\; (3, j) \mapsto (1, 4j)`$ (order $`3`$), which satisfies $`M_r(\sigma(e)) = (M_r(e))^4`$ for all six moments because $`v_{r,0}^4 = v_{r,0}`$, $`v_{r,2} = v_{r,1}^4`$, $`v_{r,3} = v_{r,1}^{16}`$, and $4r \equiv r \pmod{63}$ for $r \in \{0, 21\}$.
   Together these generate an automorphism subgroup $`\mathbb{Z}/63\mathbb{Z} \times \mathbb{F}_4^* \times C_3`$ of order $63 \times 3 \times 3 = 567$.

3. **Intra-orbit BCH protection:**
   Each single length-63 orbit carries six consecutive roots $\{0, 1, 2, 3, 4, 5\}$ (since $`4 \in C_1`$), guaranteeing intra-orbit distance at least $7$ before coupling the four orbits.

## Exact distance and spectrum verification by three independent checkers

1. **Official problem checker (`cal527.py` from #3707):**
   Running `cal527.py --check-json stabilizers_252_224_6.json --n 252 --d 6` independently parses all 28 `IXYZ` strings, checks pairwise commutation and $`\mathbb{F}_2`$-rank 28, inserts all $1 + 3 \cdot 252 + 9 \binom{252}{2} = 285{,}391$ Pauli words of weight $\le 2$ with zero collisions, and streams all $27 \binom{252}{3} = 71{,}158{,}500$ weight-3 Pauli words without using any symmetry reduction, returning `ok: true`, `n: 252`, `k: 224`, `m: 28`, `d_at_least: 6`, `pure: true`. Running `cal527.py --check-json stabilizers_252_223_6.json --n 252 --d 6` similarly certifies the 29-generator `[[252, 223, 6]]` subcode (`ok: true`, `k: 223`, `m: 29`, `d_at_least: 6`, `pure: true`).

2. **Self-contained Python certificate verifier (`verify.py`):**
   Reconstructs all 28 generators directly from the six exponent rows, checks exact agreement with `stabilizers_252_224_6.json`, `stabilizers_252_223_6.json`, and `rows.txt`, verifies the order-567 automorphism group, checks purity through weight 5, runs negative controls, and verifies the explicit weight-6 logical operator witness

   ```math
   L = X_0 X_1 X_2 Y_{75} Z_{84} Z_{95}
   ```

   (zero-based indices: sites $`(0, 0), (0, 1), (0, 2)`$ in block $0$ and $`(1, 12), (1, 21), (1, 32)`$ in block $`1`$). It commutes with all 28 checks and raises the $`\mathbb{F}_2`$-rank from $28$ to $29$, certifying exact minimum distance $d = 6$ (and giving the `[[252, 223, 6]]` subcode upon adjoining $`L`$).

3. **Independent exact $2^{28}$ Gray-code enumerator and Shor-Laflamme / MacWilliams transform (`spectrum.cpp`):**
   Reads only the raw binary check file `rows.txt` (28 lines of 504 bits), independently rechecks all $28 \times 28$ symplectic inner products and $L \in S^\perp \setminus S$, and enumerates all $2^{28} = 268{,}435{,}456$ stabilizers in Gray order:
   - $`A_0 = 1`$, and $`A_w = 0`$ for every odd weight $w$ (confirming Hermitian self-orthogonality and exact Rains shadow equality $`S_i = B_i`$).
   - Minimum nonzero stabilizer weight: $`A_{154} = 756`$ (pure through weight $`153`$).
   - Leading nonzero stabilizer weights: $`A_{154} = 756`$, $`A_{156} = 1{,}134`$, $`A_{158} = 2{,}079`$, $`A_{160} = 3{,}402`$, $`A_{162} = 30{,}849`$; trailing weights: $`A_{220} = 567`$, $`A_{222} = 189`$, $`A_{228} = 63`$, $`A_{248} = 189`$, $`A_{252} = 6`$.
   - Exact 128-bit integer Shor-Laflamme / MacWilliams normalizer enumerator through weight $6$:

     ```math
     (B_0, B_1, B_2, B_3, B_4, B_5, B_6) = (1,\; 0,\; 0,\; 0,\; 0,\; 0,\; 1{,}103{,}004).
     ```

   Every one of the $1{,}103{,}004$ weight-6 normalizer words is a genuine logical operator.

## How the code was found and boundaries explored

At $n = 252, d = 6$, there are $`W_5 = 3^5 \binom{252}{5} \approx 1.970 \times 10^{12}`$ weight-5 Pauli words. For a 4-orbit length-63 $`\mathbb{F}_4`$-linear code with 28 binary checks ($`2^{28} = 268{,}435{,}456`$) and only cyclic-plus-$`\mathbb{F}_4^*`$ symmetry ($`G = 189`$), a random seed choice averages $`W_5 / (2^{28} \cdot 189) \approx 38.8`$ weight-5 normalizer orbits ($`e^{-38.8} \approx 1.4 \times 10^{-17}`$). Imposing the order-3 Frobenius block symmetry $\sigma$ lifts the symmetry order by a factor of $3$ to $G = 567$, reducing the expected weight-5 orbit count to $\approx 12.9$ (and even fewer after intra-orbit BCH elimination). A 64-thread C++ search over the Frobenius-3 parameter space found the exact `[[252, 224, 6]]` certificate after $131{,}759$ candidates (~38 seconds).

We also explored sharper constructions at $r \le 27$ for $`(252, 6)`$ and $r \le 21$ for $`(245, 5)`$ — including $`\operatorname{SL}(2, 8)`$ permutation modules on 252 cosets (where exhaustive enumeration of all $11{,}475$ isotropic 3-Steinberg codes of rank 26 yielded 72 pure $`[[252, 226, 5]]`$ codes with $`B_5 = 27{,}216`$, and none with $`d \ge 6`$), $`A_7`$ coset modules on 252 points, $G = 1{,}134$ Frobenius-6 quadruples on $4 \times 63$ ($`247{,}752`$ codes, max $`d = 5`$), and abelian/quasi-cyclic families for $`(245, 5)`$ at $r = 20, 21$ — without reaching $`K(252, 6) \ge 225`$ or $`K(245, 5) \ge 224`$. These explorations are recorded in [trace/log.md](trace/log.md).

## Replay

From this directory, with Python 3.10+ and GCC (C++17):

```sh
python3 verify.py
g++ -O3 -std=c++17 -Wall -Wextra -Werror spectrum.cpp -o /tmp/pc90527-spectrum
/tmp/pc90527-spectrum
```

Optional full unreduced Python pass (checks all $71{,}158{,}500$ weight-3 words without using automorphism reduction, matching the official `cal527.py --check-json stabilizers_252_224_6.json --n 252 --d 6` check):

```sh
python3 verify.py --full-unreduced
```

For multicore execution of the $2^{28}$ Gray scan, compile `spectrum.cpp` with `-fopenmp`. All checks are deterministic and require no external packages, downloads, floating-point tolerances, or random seeds. Full recorded outputs are in [verification_output.txt](verification_output.txt).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
