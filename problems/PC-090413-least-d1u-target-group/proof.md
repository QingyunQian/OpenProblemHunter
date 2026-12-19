# New Structural Bounds and Exact Finite Exclusions for the Least Differentially 1-Uniform Target Group (PC-90413)

## Summary of Results

For finite abelian groups $A, B$ written additively with $|A| = d \ge 2$, a map $f : A \to B$ is **differentially 1-uniform (d1u)** if for every $a \in A \setminus \{0\}$ the discrete derivative $D_a f(x) = f(x + a) - f(x)$ is injective on $A$. Equivalently, the graph $\Gamma_f = \{(x, f(x)) : x \in A\} \subset A \times B$ is a Sidon set: every nonzero ordered difference in $\Gamma_f - \Gamma_f$ occurs at most once. Problem **PC-90413** (`OpenRSI-Foundation/physics-commons#3543`) asks to determine
$$N(d) := \min \{ |B| : |A| = d,\; A, B \text{ finite abelian},\; \exists\, f : A \to B \text{ d1u} \}$$
whenever neither $d$ nor $d + 1$ is a prime power, alongside the cyclic-domain parameter $C(d)$ where $A = C_d := \mathbb{Z}/d\mathbb{Z}$. Each d1u witness $f : A \to B$ yields a Roy–Scott weighted complex projective 2-design in $\mathbb{C}^d$ from $|B| + 1$ indexed orthonormal bases, giving $m(d) \le N(d) + 1$ for the unrestricted basis minimum of PC-11808.

This package establishes four main advances—two general structural theorems (covering natural density $1$ of even dimensions for lower bounds and natural density $1$ of all dimensions for upper bounds), a structural obstruction on non-cyclic domains with an explicit witness, and exact computer-assisted lower-bound breakthroughs in the open benchmark dimensions $d = 20$ and $d = 21$:

1. **Theorem 1 (Universal $n = d + 2$ Cyclotomic-Character Obstruction for Even $d$).** If $d \ge 2$ is even and $f : A \to B$ is d1u with $|B| = d + 2 = 2^k m$ ($m$ odd, $k \ge 1$), then $B \cong C_{2^k} \times B_{\mathrm{odd}}$ has a unique involution $t$, and for every faithful character $\eta_0$ of $C_{2^k}$, every $\chi \in \widehat{B_{\mathrm{odd}}}$, and every real character $\psi : A \to \{\pm 1\}$, the character sum $S_{\psi,\chi} = \sum_{x \in A} \psi(x)\eta_0(f_2(x))\chi(f_{\mathrm{odd}}(x))$ satisfies $|S_{\psi,\chi}|^2 = d$. Consequently:
   - **Corollary 1.1:** If $d \equiv 0 \pmod 4$ ($k = 1$), then $\eta_0 \circ f_2 : A \to \{\pm 1\}$ defines a Menon–Hadamard difference set in $A$ and $d$ must be a perfect square. Hence **$N(d) \ge d + 3$ for every non-square $d \equiv 0 \pmod 4$** (covering every open $d \equiv 0 \pmod 4$ below $144$: $20, 44, 56, 68, 76, 84, 92, 104, 116, 132, 140, \dots$).
   - **Corollary 1.2:** If $d \equiv 2 \pmod 4$ ($k \ge 2$), then $v_p(d)$ must be even for every odd prime $p \equiv -1 \pmod{2^k}$. In particular, $d \equiv 2 \pmod 8$ ($k = 2$) must be a sum of two squares (excluding open $d = 114, 154, 186, \dots$), and $d \equiv 6 \pmod{16}$ ($k = 3$) must have even exponent at every prime $p \equiv 7 \pmod 8$ (excluding open $d = 182, 230, \dots$).
   - **Corollary 1.3:** **$N(d) \ge d + 3$ holds for natural density $1$ of all even integers $d \ge 2$.** Both $k = 1$ ($C_4 \to C_6$) and $k = 2$ ($C_2 \to C_4$) are sharp.

2. **Theorem 2 (Universal $2q$ Upper-Bound Construction).** Write $d = h t$ with $t$ odd (in particular $h = 2^e$, the exact $2$-part of $d$). For any prime power $q \ge d + 1$ with $h \mid (q - 1)$, the explicit map $f : C_d \to C_2 \times \mathbb{F}_q^+$ given by $f(j t + u) = (u \bmod 2,\; \omega^j r^u)$ ($0 \le j < h$, $0 \le u < t$, $r$ a generator of $\mathbb{F}_q^\times$, $\omega = r^{(q-1)/h}$) is d1u, and the same formula without carry is d1u on $C_h \times C_t \to C_2 \times \mathbb{F}_q^+$. Consequently:
   - **Corollary 2.2:** For every $d \equiv 2 \pmod 4$, $N(d) \le C(d) \le 2q$ for the least odd prime power $q \ge d + 1$, slashing McConnell–Gross's $3p$ bound by a factor of $3/2$.
   - **Corollary 2.3:** **$N(d) \le C(d) \le (2 + o(1))d$ on a set of natural density $1$ of all integers $d \ge 2$.**
   - **New Upper-Bound Records:** Among open dimensions $d \le 125$, Theorem 2 improves on McConnell–Gross in $28$ dimensions and strictly beats **both** McConnell–Gross and Roy–Scott (including all prime-power fields $q \equiv 1 \pmod d$) in **$12$ open dimensions**: $d = 34$ ($N \le \mathbf{74}$, beating `#3243`'s $79$), $d = 38$ ($N \le \mathbf{82}$, beating `#3243`'s $97$), $d = 76$ ($N \le \mathbf{162}$ via $\mathbb{F}_{81}$), $d = 92$ ($N \le \mathbf{194}$), $d = 94$ ($N \le \mathbf{194}$), $d = 104$ ($N \le \mathbf{226}$), $d = 110$ ($N \le \mathbf{226}$), $d = 115$ ($N \le \mathbf{242}$ via $\mathbb{F}_{121}$), $d = 117$ ($N \le \mathbf{242}$), $d = 118$ ($N \le \mathbf{242}$), $d = 122$ ($N \le \mathbf{250}$ via $\mathbb{F}_{125}$), and $d = 123$ ($N \le \mathbf{250}$). We also supply explicit cyclic-target antiperiodic witnesses $C_{34} \to C_{75}$ and $C_{38} \to C_{95}$.

3. **Proposition 3 (Antiperiodicity Obstruction for $\operatorname{rank}_2(A) \ge 2$ & Explicit Non-Cyclic Witness).** No d1u map on an abelian domain $A$ with $\operatorname{rank}_2(A) \ge 2$ can satisfy $f(x + a_0) = -f(x)$ for any involution $a_0 \in A$. For the first non-cyclic domain in the open range, $A = C_2 \times C_{10}$ ($d = 20$), we provide an explicit d1u witness into $C_{37}$.

4. **Theorem 4 (Exact Lower-Bound Breakthroughs at $d = 20$ and $d = 21$).**
   - **$28 \le N(20) \le 31$** (up from $23 \le N(20) \le 31$): every abelian pair $(A, B)$ with $|A| = 20$ ($A \in \{C_{20}, C_2 \times C_{10}\}$) and $|B| \in \{23, 24, 25, 26, 27\}$ (all $10$ target isomorphism types, $20$ domain–target pairs) is excluded. Order $24$ is excluded by exact $2$-adic quotient lifting (replayed in both pure standard-library Python and C++ with bit-for-bit agreement); orders $23, 25, 26, 27$ are excluded by exact $5$-block exhaustive search with rigorously proved symmetry breaking and live positive controls.
   - **$27 \le N(21) \le 31$** (up from $25 \le N(21) \le 31$), plus exclusion of $B = C_3^3$ at order $27$: for $A = C_{21}$, targets $C_5^2$, $C_{25}$, $C_{26}$, and $C_3^3$ (as well as an independent reproduction of baseline $C_{23}$) are excluded by exact $7$-block exhaustive search with setwise-stabilizer symmetry breaking and a live positive control on $C_{21} \to C_{31}$.

**Honest scope:** This is a **partial result** on PC-90413. General evaluation of $N(d)$ remains open; the remaining open target orders below the current witnesses are $\{28, 29, 30\}$ at $d = 20$, $\{27\text{ (for }C_3 \times C_9, C_{27}\text{)}, 28, 29, 30\}$ at $d = 21$, and $\{35, \dots, 60\}$ at $d = 33$.

---

## 1. Preliminaries and Baseline

Throughout, $C_r := \mathbb{Z}/r\mathbb{Z}$, and finite abelian groups $A, B$ are written additively with $|A| = d \ge 2$ and $|B| = n$. Let $B[2] := \{b \in B : 2b = 0\}$ denote the $2$-torsion subgroup of $B$, and let $t_2(B) := |B[2]| - 1$ be the number of elements of exact order $2$.

**Definition 1.1.** A map $f : A \to B$ is *differentially 1-uniform (d1u)* if for every $a \in A \setminus \{0\}$, the map $D_a f : A \to B$ given by $D_a f(x) = f(x + a) - f(x)$ is injective.

Equivalently, the additive energy of the graph $\Gamma_f = \{(x, f(x)) : x \in A\} \subset A \times B$ attains its minimum $E(\Gamma_f) = |\{(u_1, u_2, v_1, v_2) \in \Gamma_f^4 : u_1 + u_2 = v_1 + v_2\}| = 2d^2 - d$, and the Fourier coefficients $S(\gamma, \delta) = \sum_{x \in A} \gamma(x)\delta(f(x))$ satisfy
$$\sum_{\gamma \in \widehat{A},\, \delta \in \widehat{B}} |S(\gamma, \delta)|^4 = dn(2d^2 - d), \qquad \sum_{\delta \ne 1}\sum_{\gamma \in \widehat{A}} \big(|S(\gamma, \delta)|^2 - d\big)^2 = d^2(d - 1)(n - d).$$
By Roy and Scott [1, Theorem 4.2], every d1u map $f : A \to B$ produces a weighted complex projective 2-design in $\mathbb{C}^d$ from $n + 1$ indexed orthonormal bases.

**Lemma 1.2 (Involution bound, [5, Lemma 6.1]).** *If $d$ is even and $f : A \to B$ is d1u, then for every involution $a \in A[2] \setminus \{0\}$, the image of $D_a f$ is disjoint from $B[2]$. Consequently $n \ge d + |B[2]| = d + 1 + t_2(B)$.*

*Proof.* Since $2a = 0$, $D_a f(x + a) = f(x) - f(x + a) = -D_a f(x)$ for every $x \in A$. If $D_a f(x) \in B[2]$, then $-D_a f(x) = D_a f(x)$, so $D_a f(x + a) = D_a f(x)$ with $x + a \ne x$, contradicting injectivity of $D_a f$. Since $|D_a f(A)| = d$, disjointness from $B[2]$ yields $n \ge d + |B[2]|$. $\square$

**Baseline prior to this work (`#3543`, `#3243`, `#3301`):**
- General bounds when neither $d$ nor $d + 1$ is a prime power: $d + 2 \le N(d) \le C(d) \le 2p$ ($d$ odd) and $3p$ ($d$ even), where $p$ is the least odd prime $\ge d - 1$ (McConnell–Gross [2]; lower bound $d + 2$ from Blokhuis–Jungnickel–Schmidt [3], Rubio–Torres [4], and Zhang–Cui `#3041`). In addition, Roy–Scott [1, Proposition 4.4] gives $N(d) \le C(d) \le q$ for every prime power $q \equiv 1 \pmod d$ (using $f(x) = g^{(q-1)x/d} \in \mathbb{F}_q^+$ for a generator $g$ of $\mathbb{F}_q^\times$).
- Exact and benchmark intervals: $N(14) = 20$; $23 \le N(20) \le 31$; $25 \le N(21) \le 31$; $35 \le N(33) \le 61$; plus `#3243` cyclotomic witnesses giving $N(34) \le 79$ and $N(38) \le 97$.

---

## 2. Theorem 1: Universal $n = d + 2$ Obstruction for Even Dimensions

In review `#3301`, the specific instance $20 \to 22$ was excluded by noting that $g(x) = (-1)^{f(x)}$ has vanishing off-zero autocorrelation, forcing $20$ to be a square. We now lift this mechanism into a universal cyclotomic-character and autocorrelation theorem covering **all** even dimensions $d$ at target order $n = d + 2$.

**Theorem 1.** *Let $d \ge 2$ be even, and write $d + 2 = 2^k m$ with $k \ge 1$ and $m$ odd. Suppose there exists a d1u map $f : A \to B$ with $|A| = d$ and $|B| = d + 2$. Then:*
1. *$B$ has cyclic Sylow $2$-subgroup $C_{2^k}$ and a unique involution $t$, so $B \cong C_{2^k} \times B_{\mathrm{odd}}$ with $|B_{\mathrm{odd}}| = m$. Write $f = (f_2, f_{\mathrm{odd}})$ in this decomposition.*
2. *Let $\eta_0 : C_{2^k} \to \langle \zeta_{2^k} \rangle$ be any faithful character of order $2^k$ (so $\eta_0(2^{k-1}) = -1$, where $\zeta_{2^k} = e^{2\pi i / 2^k}$). Then for every real character $\psi : A \to \{\pm 1\}$ and every character $\chi \in \widehat{B_{\mathrm{odd}}}$, the algebraic integer*
   $$S_{\psi,\chi} := \sum_{x \in A} \psi(x)\,\eta_0(f_2(x))\,\chi(f_{\mathrm{odd}}(x)) \in \mathbb{Z}[\zeta_{2^k \exp(B_{\mathrm{odd}})}]$$
   *satisfies*
   $$|S_{\psi,\chi}|^2 = d.$$
3. *Equivalently, for every real character $\psi : A \to \{\pm 1\}$, the projected $B_{\mathrm{odd}}$-vector $a_\psi(y) := \sum_{x \in A : f_{\mathrm{odd}}(x) = y} \psi(x)\eta_0(f_2(x)) \in \mathbb{Z}[\zeta_{2^k}]$ has perfect zero off-zero autocorrelation on $B_{\mathrm{odd}}$:*
   $$\sum_{y \in B_{\mathrm{odd}}} a_\psi(y + z)\,\overline{a_\psi(y)} = d \cdot \delta_{z, 0} \qquad (\forall\, z \in B_{\mathrm{odd}}).$$

*Proof.*
**Step 1 (Structure of $B$ and omitted pairs).** Since $d$ is even, Lemma 1.2 gives $|B[2]| \le |B| - d = 2$. Because $|B| = d + 2$ is even, Cauchy's theorem guarantees an involution in $B$, so $|B[2]| = 2$. Thus $B$ has a unique involution $t$, which forces its Sylow $2$-subgroup to be cyclic of order $2^k$; hence $B \cong C_{2^k} \times B_{\mathrm{odd}}$ with $|B_{\mathrm{odd}}| = m$ odd, and $t = (2^{k-1}, 0)$. Pairing each element $b \in B$ with $-b$ cancels all non-$2$-torsion elements in the group sum, leaving $\sum_{b \in B} b = t$.

For every $a \in A \setminus \{0\}$, telescoping yields $\sum_{x \in A} D_a f(x) = \sum_{x \in A} (f(x+a) - f(x)) = 0$. Since $D_a f$ is injective on $A$ and $|B| - |A| = 2$, the image $D_a f(A)$ omits exactly two distinct elements $\{u_a, v_a\} \subset B$, and their sum satisfies
$$u_a + v_a = \sum_{b \in B} b - \sum_{x \in A} D_a f(x) = t.$$

**Step 2 (Purely imaginary autocorrelations).** Let $\eta = \eta_0 \otimes \chi \in \widehat{B}$. Since $\chi(0) = 1$, we have $\eta(t) = \eta_0(2^{k-1}) = -1$, so $\eta$ is nontrivial and $\sum_{b \in B} \eta(b) = 0$. Moreover, for every $a \in A \setminus \{0\}$,
$$\eta(u_a)\eta(v_a) = \eta(u_a + v_a) = \eta(t) = -1 \implies \eta(v_a) = -\eta(u_a)^{-1} = -\overline{\eta(u_a)},$$
because $|\eta(u_a)| = 1$. Therefore the autocorrelation at shift $a \ne 0$,
$$R_\eta(a) := \sum_{x \in A} \eta(D_a f(x)) = \sum_{b \in B} \eta(b) - \big(\eta(u_a) + \eta(v_a)\big) = -\big(\eta(u_a) - \overline{\eta(u_a)}\big) = -2i\,\operatorname{Im}(\eta(u_a)),$$
is **purely imaginary** for every $a \in A \setminus \{0\}$.

**Step 3 (Cancellation in $|S_{\psi,\chi}|^2$).** Note that for every $a \in A \setminus \{0\}$, substituting $y = x - a$ gives
$$R_\eta(-a) = \sum_{x \in A} \eta(f(x - a) - f(x)) = \sum_{y \in A} \eta(-(f(y + a) - f(y))) = \overline{R_\eta(a)} = -R_\eta(a),$$
because $R_\eta(a) \in i\mathbb{R}$. In particular, if $a = -a$ (an involution in $A$), then $R_\eta(a) = -R_\eta(a) = 0$. Now let $\psi : A \to \{\pm 1\}$ be any real character; then $\psi(-a) = \overline{\psi(a)} = \psi(a)$ for all $a \in A$. Expanding $|S_{\psi,\chi}|^2$ yields
$$|S_{\psi,\chi}|^2 = \sum_{x, y \in A} \psi(y - x)\,\eta(f(y) - f(x)) = \sum_{a \in A} \psi(a) R_\eta(a) = d + \sum_{a \in A \setminus \{0\}} \psi(a) R_\eta(a).$$
In the off-zero sum, each involution $a$ contributes $0$, and every non-involution pair $\{a, -a\}$ contributes $\psi(a) R_\eta(a) + \psi(-a) R_\eta(-a) = \psi(a)(R_\eta(a) - R_\eta(a)) = 0$. Hence $|S_{\psi,\chi}|^2 = d$.

**Step 4 (Equivalent autocorrelation on $B_{\mathrm{odd}}$).** Observe that $S_{\psi,\chi} = \sum_{y \in B_{\mathrm{odd}}} a_\psi(y)\chi(y) = \widehat{a_\psi}(\chi)$. By Fourier inversion on the finite abelian group $B_{\mathrm{odd}}$, the identity $|\widehat{a_\psi}(\chi)|^2 = d$ for all $\chi \in \widehat{B_{\mathrm{odd}}}$ is equivalent to $\sum_{y \in B_{\mathrm{odd}}} a_\psi(y + z)\overline{a_\psi(y)} = d \cdot \delta_{z, 0}$ for all $z \in B_{\mathrm{odd}}$. $\square$

### Corollaries of Theorem 1

**Corollary 1.1 (All non-square $d \equiv 0 \pmod 4$).** *If $d \equiv 0 \pmod 4$ is not a perfect square, then $N(d) \ge d + 3$.*

*Proof.* Here $d + 2 \equiv 2 \pmod 4$, so $k = 1$ and $\eta_0 : C_2 \to \{\pm 1\}$ is real-valued. Hence $\operatorname{Im}(\eta_0(u_a)) = 0$, so $R_{\eta_0}(a) = 0$ identically for **every** $a \in A \setminus \{0\}$. Taking $\chi = 1$, for **every** character $\psi \in \widehat{A}$ (real or complex), $|\sum_{x \in A} \psi(x)\eta_0(f_2(x))|^2 = d$ (so $f_2^{-1}(1)$ is a Menon–Hadamard difference set in $A$). In particular, at $\psi = 1$, $S_{1, 1} = \sum_{x \in A} \eta_0(f_2(x)) \in \mathbb{Z}$ satisfies $S_{1, 1}^2 = d$, forcing $d$ to be a perfect square. $\square$

Corollary 1.1 immediately implies $N(d) \ge d + 3$ for every open $d \equiv 0 \pmod 4$ below $144$ ($d = 20, 44, 56, 68, 76, 84, 92, 104, 116, 132, 140, \dots$), as well as every odd power of $2$ ($d = 8, 32, 128, \dots$, though $d = 2^r$ already has $N(d) = d + 1$ only when $d+1$ is a Fermat prime, and $N(d) = d$ is impossible for $2^r$ since no planar function exists in characteristic $2$).

**Corollary 1.2 (Cyclotomic prime-splitting obstruction for $d \equiv 2 \pmod 4$).** *Let $d \ge 2$ be even with $2^k \parallel (d + 2)$ and $k \ge 2$. If there exists a d1u map $f : A \to B$ with $|A| = d$ and $|B| = d + 2$, then $v_p(d)$ is even for every odd prime $p \equiv -1 \pmod{2^k}$. Consequently:*
- *For $d \equiv 2 \pmod 8$ ($k = 2$), $d$ must be a sum of two integer squares ($v_p(d)$ even for all $p \equiv 3 \pmod 4$); thus $N(d) \ge d + 3$ for open $d = 114, 154, 186, \dots$*
- *For $d \equiv 6 \pmod{16}$ ($k = 3$), $v_p(d)$ must be even for all $p \equiv 7 \pmod 8$; thus $N(d) \ge d + 3$ for open $d = 182, 230, \dots$*

*Proof.* Taking $\psi = 1, \chi = 1$ in Theorem 1 yields $\alpha := S_{1, 1} \in \mathbb{Z}[\zeta_{2^k}]$ with $\alpha \bar{\alpha} = d$. The ring of integers of $K = \mathbb{Q}(\zeta_{2^k})$ is $\mathcal{O}_K = \mathbb{Z}[\zeta_{2^k}]$, and $\operatorname{Gal}(K/\mathbb{Q}) \cong (\mathbb{Z}/2^k\mathbb{Z})^\times$, where $r \bmod 2^k$ acts by $\sigma_r(\zeta_{2^k}) = \zeta_{2^k}^r$ and complex conjugation is $\sigma_{-1}$. Let $p$ be an odd prime with $p \equiv -1 \pmod{2^k}$. Since $p \nmid 2^k$, $p$ is unramified in $K$, and the decomposition group of every prime ideal $\mathfrak{p} \subset \mathcal{O}_K$ lying above $p$ is generated by the Frobenius automorphism $\operatorname{Frob}_p = \sigma_p = \sigma_{-1}$. Hence $\overline{\mathfrak{p}} = \sigma_{-1}(\mathfrak{p}) = \mathfrak{p}$, and taking $\mathfrak{p}$-adic valuations of the ideal factorization $(\alpha)(\bar{\alpha}) = (d)$ gives
$$v_p(d) = v_{\mathfrak{p}}(d) = v_{\mathfrak{p}}(\alpha) + v_{\mathfrak{p}}(\bar{\alpha}) = v_{\mathfrak{p}}(\alpha) + v_{\overline{\mathfrak{p}}}(\alpha) = 2\,v_{\mathfrak{p}}(\alpha),$$
which is even. (Remark: in $(\mathbb{Z}/2^k\mathbb{Z})^\times = \langle -1 \rangle \times \langle 5 \rangle$ for $k \ge 3$, an odd residue $p \equiv (-1)^\epsilon 5^s \pmod{2^k}$ satisfies $-1 \in \langle p \bmod 2^k \rangle$ if and only if $\epsilon = 1$ and $p^r \equiv -1$ for an odd $r$, which holds if and only if $2^{k-2} \mid rs \iff 2^{k-2} \mid s \iff p \equiv -1 \pmod{2^k}$; thus $p \equiv -1 \pmod{2^k}$ is the exact characterization of primes with $\overline{\mathfrak{p}} = \mathfrak{p}$.) $\square$

**Corollary 1.3 (Natural density $1$ of all even integers).** *The set of even integers $d \ge 2$ satisfying $N(d) \ge d + 3$ has relative natural density $1$ inside $2\mathbb{Z}_{>0}$.*

*Proof.* Let $E \subset 2\mathbb{Z}_{>0}$ be the set of even positive integers not excluded by Corollaries 1.1 and 1.2. Partition $2\mathbb{Z}_{>0} = \bigsqcup_{k=1}^\infty S_k$, where $S_k = \{d \in 2\mathbb{Z}_{>0} : 2^k \parallel (d + 2)\} = \{d > 0 : d \equiv 2^k - 2 \pmod{2^{k+1}}\}$. Fix any integer $K \ge 1$. For any $X \ge 1$,
$$\frac{|E \cap [1, X]|}{X/2} \le \frac{2}{X} \sum_{k=1}^K |E \cap S_k \cap [1, X]| + \frac{2}{X}\left|\bigcup_{k > K} (S_k \cap [1, X])\right|.$$
The tail $\bigcup_{k > K} S_k = \{d > 0 : d \equiv -2 \pmod{2^{K+1}}\}$ has asymptotic density $2^{-(K+1)}$ in $\mathbb{Z}_{>0}$, so its contribution to the right-hand side has $\limsup_{X \to \infty}$ at most $2^{-K}$.
- For $k = 1$, Corollary 1.1 forces every $d \in E \cap S_1$ to be a square, so $|E \cap S_1 \cap [1, X]| \le \sqrt{X} = o(X)$.
- For each fixed $k \ge 2$, let $\mathcal{P}_k = \{p \text{ prime} : p \equiv -1 \pmod{2^k}\}$. By Dirichlet's theorem on primes in arithmetic progressions, $\sum_{p \in \mathcal{P}_k} \frac{1}{p} = \infty$. By Corollary 1.2, every $d \in E \cap S_k$ avoids $p \parallel d$ (equivalently, avoids $p - 1$ residue classes modulo $p^2$) for every $p \in \mathcal{P}_k$. For any finite subset $F \subset \mathcal{P}_k$, the Chinese Remainder Theorem gives
  $$\limsup_{X \to \infty} \frac{|E \cap S_k \cap [1, X]|}{X} \le \prod_{p \in F} \left(1 - \frac{p - 1}{p^2}\right) \le \exp\!\left(-\sum_{p \in F} \left(\frac{1}{p} - \frac{1}{p^2}\right)\right).$$
  Since $\sum_{p \in \mathcal{P}_k} \frac{1}{p} = \infty$ while $\sum_p \frac{1}{p^2} < \infty$, letting $F$ exhaust $\mathcal{P}_k$ forces $\lim_{X \to \infty} |E \cap S_k \cap [1, X]| / X = 0$.

Therefore $\limsup_{X \to \infty} |E \cap [1, X]| / (X/2) \le 2^{-K}$ for every $K \ge 1$. Letting $K \to \infty$ gives $\lim_{X \to \infty} |E \cap [1, X]| / (X/2) = 0$. $\square$

**Remark 1.4 (Sharpness of Theorem 1).** Both $k = 1$ and $k = 2$ are sharp: $d = 4 = 2^2$ admits the d1u map $f = [0, 0, 1, 4] : C_4 \to C_6$ ($k = 1, m = 3$), and $d = 2 = 1^2 + 1^2$ admits $f = [0, 1] : C_2 \to C_4$ ($k = 2, m = 1$). Both witnesses are verified (including direct checks of $u_a + v_a = t$, $R_\eta(a) \in i\mathbb{R}$, $|S_{\psi,\chi}|^2 = d$, and zero off-zero autocorrelation on $B_{\mathrm{odd}}$) in `verify_all.py`.

---

## 3. Theorem 2: Universal $2q$ Upper-Bound Construction

McConnell and Gross [2] proved $C(d) \le 2p$ for odd $d$ and $C(d) \le 3p$ for even $d$, where $p$ is the least odd prime $\ge d - 1$, using a quadratic map into $C_2 \times C_p$ (odd $d$) or $C_3 \times C_p$ (even $d$). We introduce a multiplicative-exponent-plus-parity construction into $C_2 \times \mathbb{F}_q^+$ that eliminates the factor-$3$ penalty on even $d$ whenever the $2$-part of $d$ divides $q - 1$, and simultaneously harnesses non-prime prime powers $q = p^r$ (including on odd $d$).

**Theorem 2.** *Let $d \ge 2$ be an integer, and write $d = h t$ with $t \ge 1$ odd. Let $q \ge d + 1$ be any prime power such that $h \mid (q - 1)$. Choose a multiplicative generator $r$ of $\mathbb{F}_q^\times$ and put $M := (q - 1)/h \ge t$ and $\omega := r^M$ (of exact order $h$ in $\mathbb{F}_q^\times$). Then:*
1. *(Cyclic domain)* *Writing every $x \in \{0, \dots, d - 1\}$ uniquely as $x = j t + u$ ($0 \le j < h$, $0 \le u < t$), the map*
   $$f : C_d \to C_2 \times \mathbb{F}_q^+, \qquad f(j t + u) := \big(u \bmod 2,\;\; \omega^j r^u\big)$$
   *is d1u. Hence $N(d) \le C(d) \le 2q$.*
2. *(Direct-product domain)* *The map $f_{\mathrm{dp}} : C_h \times C_t \to C_2 \times \mathbb{F}_q^+$ defined by $f_{\mathrm{dp}}(j, u) := (u \bmod 2,\; \omega^j r^u)$ ($0 \le j < h$, $0 \le u < t$) is also d1u.*

*Proof.* First observe that because $q - 1 \ge d = ht$, we have $M = (q - 1)/h \ge t$. Consequently, as $(j, u)$ ranges over $\{0, \dots, h - 1\} \times \{0, \dots, t - 1\}$, the integer $j M + u$ lies in $[0, hM) = [0, q - 1)$ and determines $(j, u)$ uniquely (by division by $M$, since $0 \le u < t \le M$). Because $r$ has exact order $q - 1$ in $\mathbb{F}_q^\times$, the map $(j, u) \mapsto \omega^j r^u = r^{jM + u}$ is injective from $\{0, \dots, h - 1\} \times \{0, \dots, t - 1\}$ into $\mathbb{F}_q^\times$.

**(1) Cyclic domain $C_d$.** Fix any nonzero shift $a \in \{1, \dots, d - 1\}$, written uniquely as $a = k t + s$ with $0 \le k < h$, $0 \le s < t$, and $(k, s) \ne (0, 0)$. For any $x = jt + u \in C_d$:
- **Case 1 (unwrapped: $0 \le u < t - s$).** Then $u + s < t$, so $x + a \equiv ((j + k) \bmod h)t + (u + s) \pmod d$, and
  $$D_a f(jt + u) = \big(s \bmod 2,\;\; \omega^j (\omega^k r^s - 1)\, r^u\big).$$
  The exponent of $r$ in $\omega^k r^s = r^{kM + s}$ satisfies $1 \le kM + s \le (h - 1)M + (t - 1) < hM = q - 1$, so $\omega^k r^s \ne 1$ and the constant multiplier $c_1 := \omega^k r^s - 1 \in \mathbb{F}_q^\times$ is nonzero. Since $(j, u) \mapsto \omega^j r^u$ is injective, $D_a f$ is injective on the unwrapped set.
- **Case 2 (wrapped: $t - s \le u < t$, which occurs only when $s \ge 1$).** Then $u + s - t \in [0, s)$, so $x + a \equiv ((j + k + 1) \bmod h)t + (u + s - t) \pmod d$, and
  $$D_a f(jt + u) = \big((s - t) \bmod 2,\;\; \omega^j (\omega^{k+1} r^{s - t} - 1)\, r^u\big).$$
  Because $t$ is **odd**, $(s - t) \bmod 2 \equiv (s + 1) \bmod 2 \ne s \bmod 2$, so no wrapped output can ever equal an unwrapped output! Moreover, the exponent of $r$ in $\omega^{k+1} r^{s - t} = r^{(k+1)M + s - t}$ satisfies
  $$1 \le M - t + 1 \le (k + 1)M + s - t \le hM - 1 = q - 2 < q - 1$$
  (using $M \ge t$, $0 \le k \le h - 1$, and $1 \le s \le t - 1$). Thus $c_2 := \omega^{k+1} r^{s - t} - 1 \in \mathbb{F}_q^\times$ is nonzero, and injectivity of $(j, u) \mapsto \omega^j r^u$ makes $D_a f$ injective on the wrapped set as well.

Combining Cases 1 and 2 proves $D_a f$ is injective on $C_d$ for every $a \ne 0$.

**(2) Direct-product domain $C_h \times C_t$.** For any nonzero shift $(k, s) \in C_h \times C_t$, Case 1 ($0 \le u < t - s$) is identical. In Case 2 ($t - s \le u < t$, $s \ge 1$), there is no carry into $j$, so the multiplier is $c_2' = \omega^k r^{s - t} - 1$ with exponent $kM + s - t$. If $k = 0$, then $-(q - 2) \le -(t - 1) \le s - t \le -1$, so $r^{s - t} \ne 1$. If $1 \le k \le h - 1$, then $1 \le M + 1 - t \le kM + s - t \le (h - 1)M - 1 < q - 1$, so $r^{kM + s - t} \ne 1$. Again the first coordinate $(s - t) \bmod 2 \ne s \bmod 2$ separates the two cases, so $D_{(k, s)} f_{\mathrm{dp}}$ is injective. $\square$

**Remark 2.1 (Optimal choice of $h$ and sharpness of $q \ge d + 1$).** Taking $h = 2^e$ (the exact $2$-part of $d$, so $t = d / 2^e$ is odd) imposes the weakest divisibility condition $2^e \mid (q - 1)$ on $q$. The threshold $q \ge d + 1$ is sharp for this formula: if $q \le d$ and $h \mid (q - 1)$, then $M = (q - 1)/h \le t - 1$, so $\omega^0 r^M = \omega^1 r^0$, causing $f(M) = f(t)$ (or at shift $a = t$, $D_t f(0)$ and $D_t f(M)$ collide whenever $M$ is even, and in fact $(0, M)$ and $(1, 0)$ share the same $\mathbb{F}_q$-coordinate).

### Corollaries and New Record Witnesses from Theorem 2

**Corollary 2.2 ($d \equiv 2 \pmod 4$).** *For every integer $d \equiv 2 \pmod 4$, $N(d) \le C(d) \le 2q$ where $q$ is the least odd prime power $\ge d + 1$.*

*Proof.* Write $d = 2 t$ with $t$ odd ($h = 2$). Every odd prime power $q \ge d + 1$ satisfies $2 \mid (q - 1)$, so Theorem 2 applies directly. $\square$

**Corollary 2.3 (Natural density $1$ upper bound $(2 + o(1))d$).** *For every $\delta > 0$, the set of integers $d \ge 2$ satisfying $N(d) \le C(d) \le (2 + \delta)d$ has natural density $1$. Equivalently, $N(d) \le C(d) \le (2 + o(1))d$ on a set of natural density $1$ of all positive integers.*

*Proof.* Fix $\delta > 0$ and $\varepsilon > 0$, and choose $K \ge 1$ such that $2^{-K} < \varepsilon$. Partition $\mathbb{Z}_{\ge 2} = \bigsqcup_{e=0}^{K-1} T_e \sqcup T_{\ge K}$, where $T_e = \{d \ge 2 : v_2(d) = e\}$ and $T_{\ge K} = \{d \ge 2 : 2^K \mid d\}$ has natural density $2^{-K}$. For each fixed $0 \le e < K$, the prime number theorem in arithmetic progressions modulo $2^e$ gives $\pi(x; 2^e, 1) \sim \frac{1}{\varphi(2^e)} \frac{x}{\ln x}$, so $\pi((1 + \delta)x; 2^e, 1) - \pi(x; 2^e, 1) \to \infty$ as $x \to \infty$. Hence there exists $X_e(\delta)$ such that every $d \in T_e$ with $d \ge X_e(\delta)$ admits a prime $q \equiv 1 \pmod{2^e}$ in $[d + 1, (1 + \delta)d]$, giving $C(d) \le 2q \le (2 + 2\delta)d$ by Theorem 2. Letting $X_0 = \max_{0 \le e < K} X_e(\delta)$, for all $X \ge X_0$ the fraction of $d \in [2, X]$ violating $C(d) \le (2 + 2\delta)d$ is at most $\frac{X_0}{X} + 2^{-K} + \frac{1}{X}$. Taking $X \to \infty$ and then $\varepsilon \to 0$ (and replacing $\delta$ by $\delta/2$) proves the claim. $\square$

**Table 1 — All 12 Open Dimensions $d \le 125$ Where Theorem 2 Strictly Beats Both McConnell–Gross and Roy–Scott.**
Every entry below is explicitly constructed and verified in `verify_all.py` and independently passed the proposal checker `verify_all.py --check-map`:

| Open $d$ | $2^e = v_2$-part | Theorem 2 target $B$ | **New bound $2q$** | Previous best (MG / RS / `#3243`) | Improvement |
|---:|---:|:---|---:|:---|---:|
| 34 | 2 | $C_2 \times C_{37}$ | **74** | 79 (`#3243`), 103 (RS), 111 (MG) | $-5$ (vs `#3243`), $-29$ (vs RS) |
| 38 | 2 | $C_2 \times C_{41}$ | **82** | 97 (`#3243`), 111 (MG), 191 (RS) | $-15$ (vs `#3243`), $-29$ (vs MG) |
| 76 | 4 | $C_2 \times C_3^4$ ($\mathbb{F}_{81}$) | **162** | 229 (RS), 237 (MG) | $-67$ |
| 92 | 4 | $C_2 \times C_{97}$ | **194** | 277 (RS), 291 (MG) | $-83$ |
| 94 | 2 | $C_2 \times C_{97}$ | **194** | 283 (RS), 291 (MG) | $-89$ |
| 104 | 8 | $C_2 \times C_{113}$ | **226** | 309 (MG), 313 (RS) | $-83$ |
| 110 | 2 | $C_2 \times C_{113}$ | **226** | 327 (MG), 331 (RS) | $-101$ |
| 115 | 1 | $C_2 \times C_{11}^2$ ($\mathbb{F}_{121}$) | **242** | 254 (MG), 461 (RS) | $-12$ (odd $d$, non-prime $q$) |
| 117 | 1 | $C_2 \times C_{11}^2$ ($\mathbb{F}_{121}$) | **242** | 254 (MG), 937 (RS) | $-12$ (odd $d$, non-prime $q$) |
| 118 | 2 | $C_2 \times C_{11}^2$ ($\mathbb{F}_{121}$) | **242** | 381 (MG), 709 (RS) | $-139$ |
| 122 | 2 | $C_2 \times C_5^3$ ($\mathbb{F}_{125}$) | **250** | 367 (RS), 381 (MG) | $-117$ |
| 123 | 1 | $C_2 \times C_5^3$ ($\mathbb{F}_{125}$) | **250** | 254 (MG), 739 (RS) | $-4$ (odd $d$, non-prime $q$) |

*(Note: At $d = 62$, Theorem 2 gives $134 < 183$ (MG), while Roy–Scott already yields $125 = 5^3 \equiv 1 \pmod{62}$; similarly at $d = 119$, Theorem 2 gives $242 < 254$ (MG), while Roy–Scott yields $239 \equiv 1 \pmod{119}$. Those dimensions are therefore omitted from Table 1.)*

In addition, targeted tabu search in the antiperiodic cyclic-target class $f(x + d/2) = -f(x)$ produced two explicit **cyclic-target** witnesses improving on `#3243` ($79$ and $97$):
- $C_{34} \to C_{75}$: `f = [4, 68, 25, 38, 28, 63, 34, 55, 57, 53, 45, 73, 23, 59, 60, 54, 51, 71, 7, 50, 37, 47, 12, 41, 20, 18, 22, 30, 2, 52, 16, 15, 21, 24]`.
- $C_{38} \to C_{95}$: `f = [8, 2, 41, 4, 45, 71, 5, 6, 21, 82, 84, 34, 62, 65, 72, 53, 58, 44, 64, 87, 93, 54, 91, 50, 24, 90, 89, 74, 13, 11, 61, 33, 30, 23, 42, 37, 51, 31]`.

---

## 4. Proposition 3: Antiperiodicity Obstruction for $\operatorname{rank}_2(A) \ge 2$ and Non-Cyclic Witness $C_2 \times C_{10} \to C_{37}$

For cyclic even domains $C_{2m}$, the known optimal/record maps at $d = 20$ ($C_{20} \to C_{31}$), $d = 34$ ($C_{34} \to C_{75}$), and $d = 38$ ($C_{38} \to C_{95}$) all exploit the antiperiodic ansatz $f(x + m) = -f(x)$ (cutting the number of free values in half). The following structural proposition shows that this ansatz is **identically impossible** whenever the domain $A$ is non-cyclic at the prime $2$.

**Proposition 3.** *Let $A, B$ be finite abelian groups with $\operatorname{rank}_2(A) \ge 2$ (equivalently, $|A[2]| \ge 4$). Then no d1u map $f : A \to B$ satisfies $f(x + a_0) = -f(x)$ for all $x \in A$ with respect to any involution $a_0 \in A[2] \setminus \{0\}$.*

*Proof.* Since $|A[2]| \ge 4$, choose a second involution $a_1 \in A[2] \setminus \{0, a_0\}$. Then $2a_0 = 2a_1 = 0$ and $a_0 + a_1 \ne 0$. For every $x \in A$, using $f(y + a_0) = -f(y)$ twice and $2a_1 = 0$, we obtain
$$D_{a_1} f(x + a_0 + a_1) = f(x + a_0 + 2a_1) - f(x + a_0 + a_1) = f(x + a_0) - f(x + a_1 + a_0) = -f(x) + f(x + a_1) = D_{a_1} f(x).$$
Because $x + a_0 + a_1 \ne x$, $D_{a_1} f$ fails to be injective on $A$. $\square$

For the first open dimension with a non-cyclic domain, $d = 20$, $A = C_2 \times C_{10}$ has $\operatorname{rank}_2(A) = 2$, so no antiperiodic map exists. Dropping the antiperiodic ansatz and running general tabu search yielded an explicit d1u witness into $C_{37}$ (lexicographic order on $(a, b) \in C_2 \times C_{10}$ with $b$ varying fastest):
$$f : C_2 \times C_{10} \to C_{37}, \qquad f = [0, 13, 36, 15, 7, 31, 20, 31, 2, 9, 33, 8, 17, 31, 31, 34, 19, 3, 4, 35],$$
verified by `verify_all.py` (exact additive energy $E = 780$ and exact splitting-field Fourier moments) and by the proposal checker `verify_all.py --check-map`.

---

## 5. Theorem 4: Exact Lower Bounds $N(20) \ge 28$ and $N(21) \ge 27$

**Theorem 4.**
1. *For $d = 20$, no d1u map $f : A \to B$ exists for either abelian domain $A \in \{C_{20}, C_2 \times C_{10}\}$ and any abelian target group $B$ of order $|B| \le 27$. Combining with the baseline witness $C_{20} \to C_{31}$ gives **$28 \le N(20) \le 31$**.*
2. *For $d = 21$ (unique abelian domain $A = C_{21}$), no d1u map $f : C_{21} \to B$ exists for any abelian target group $B$ of order $|B| \le 26$, nor for $B = C_3^3$ at order $27$. Combining with the baseline witness $C_{21} \to C_{31}$ gives **$27 \le N(21) \le 31$**.*

### Enumeration of All Abelian Group Isomorphism Types

By the structure theorem for finite abelian groups:
- Order $20$: $C_{20} \cong C_5 \times C_4$ and $C_2 \times C_{10} \cong C_5 \times C_2^2$ ($2$ groups).
- Order $21$: $C_{21} \cong C_7 \times C_3$ ($1$ group).
- Orders $\le 22$ at $d = 20$ and orders $\le 24$ at $d = 21$ are already excluded (Section 1 / Theorem 1 / baseline `#3543`).
- Target groups of orders $23$–$27$:
  - $|B| = 23$: $C_{23}$ ($1$ group).
  - $|B| = 24$: $C_{24}$, $C_2 \times C_{12}$, $C_2^2 \times C_6$ ($3$ groups).
  - $|B| = 25$: $C_{25}$, $C_5^2$ ($2$ groups).
  - $|B| = 26$: $C_{26}$ ($1$ group).
  - $|B| = 27$: $C_{27}$, $C_3 \times C_9$, $C_3^3$ ($3$ groups).

Every single $(A, B)$ pair for $d = 20, |B| \in \{23, 24, 25, 26, 27\}$ ($2 \times 10 = 20$ pairs) and for $d = 21, |B| \in \{25, 26\}$ plus $C_3^3$ ($4$ new pairs, plus independent reproduction of baseline $C_{21} \to C_{23}$) is covered below.

---

### 5.1 Exact $2$-Adic Quotient-Lifting Exclusion for $d = 20 \to |B| = 24$

First, $B = C_2^2 \times C_6$ has $|B[2]| = 8 > 4 = 24 - 20$, so Lemma 1.2 excludes both $C_{20} \to C_2^2 \times C_6$ and $C_2 \times C_{10} \to C_2^2 \times C_6$ analytically.

For the two remaining targets $B \in \{C_{24}, C_2 \times C_{12}\}$, write $B = H_8 \times C_3$ where $H_8 = C_8$ (for $C_{24}$) or $H_8 = C_4 \times C_2$ (for $C_2 \times C_{12}$). Projecting a hypothetical d1u map $f : A \to B$ along the surjection $\pi_k : B \to H_k$ onto successive $2$-group quotients of orders $k = 2, 4, 8$ (specifically $C_2 \leftarrow C_4 \leftarrow C_8$ for $C_{24}$, and $C_2 \leftarrow C_4 \leftarrow C_4 \times C_2$ for $C_2 \times C_{12}$, where $C_4$ is the first factor of $C_4 \times C_2$) must satisfy exact fiber-multiplicity and involution-avoidance constraints. Write $f \bmod H_8$ via three bit-vectors $(X, Y, Z) \in \{0, 1\}^{20}$ such that the $H_4 = C_4$ projection is $X + 2Y \bmod 4$ and the $H_8$ projection is $X + 2Y + 4Z \bmod 8$ (for $C_8$) or $(X + 2Y \bmod 4,\, Z)$ (for $C_4 \times C_2$). For each canonical shift $a$ (one representative from each inverse pair $\{a, -a\} \subset A \setminus \{0\}$; note $D_{-a} f(x) = -D_a f(x - a)$ has identical negated multiplicities):

**Stage 1 (Binary projection $X : A \to C_2$).**
- Every residue in $C_2$ has preimage size $12$ in $B$, so $bc(X, a) := |\{x \in A : X(x + a) \ne X(x)\}|$ satisfies $8 \le bc(X, a) \le 12$ and is even (since $\sum_{x \in A} (X(x+a) - X(x)) \equiv 0 \pmod 2$).
- For an involution $a \in A[2] \setminus \{0\}$, $D_a f$ omits $B[2]$. Every element of $B[2]$ lies in $\ker(B \to C_2)$ (since $2 \cdot (1, \cdot) \ne 0$ in $C_8$ and $2 \cdot (1, \cdot) \ne 0$ in $C_4 \times C_2$). Specifically, $|\ker(B \to C_2) \cap B[2]| = |B[2]|$, which equals $2$ for $C_{24}$ and $4$ for $C_2 \times C_{12}$. Therefore the multiplicity of $0 \in C_2$ in $D_a X$ is $20 - bc(X, a) \le 12 - |B[2]|$, i.e., $bc(X, a) \in \{10, 12\}$ for $C_{24}$ and $bc(X, a) = 12$ for $C_2 \times C_{12}$.
- Replacing $X$ by $1 - X$ (translation by $1 \in C_2$) allows assuming support weight $w = |X^{-1}(1)| \le 10$. Summing $bc(X, a)$ over all $19$ nonzero shifts $a \in A \setminus \{0\}$ gives
  $$2w(20 - w) = \sum_{a \ne 0} bc(X, a) \ge 10 + 18 \cdot 8 = 154,$$
  since $A$ has at least one involution ($bc \ge 10$) and at most $18$ non-involutions ($bc \ge 8$). Since $2 \cdot 5 \cdot 15 = 150 < 154$, this forces **$6 \le w \le 10$**.
- By $A$-translation, we may assume $X(0) = 1$, and we reduce modulo the full affine group $\operatorname{Aff}(A) = A \rtimes \operatorname{Aut}(A)$ (plus $X \leftrightarrow 1 - X$ when $w = 10$), retaining the lexicographically least bitmask representative per equivalence class.

**Stage 2 ($H_4 = C_4$ lift $Y : A \to \{0, 1\}$).**
- Given $X$ with $X(0) = 1$ and $w \le 10$, let $j = \min\{x : X(x) = 0\}$. Translation in $C_4$ by $+2$ flips $Y$ everywhere while fixing $X$, allowing us to normalize $Y(0) = 0$. The affine automorphism $z \mapsto 3z + 2 \pmod 4$ of $C_4$ lifts to an automorphism-plus-translation of $B$ (multiplication by $3$ on $C_8$ or on the $C_4$ factor of $C_4 \times C_2$, followed by adding $2$); modulo $2$ it preserves $X$, on $X(x) = 1$ ($z \in \{1, 3\}$) it gives $3(1)+2 \equiv 1$ and $3(3)+2 \equiv 3 \pmod 4$ (fixing $Y(x)$, hence fixing $Y(0) = 0$!), while on $X(x) = 0$ ($z \in \{0, 2\}$) it swaps $0 \leftrightarrow 2$ (flipping $Y(x)$). Thus we may normalize **$Y(0) = 0$ and $Y(j) = 0$** with zero loss of generality.
- For each canonical shift $a$, the $C_4$ difference $D_a(X + 2Y) \bmod 4$ has low bit $z(x) = X(x) \oplus X(x + a)$ and high bit $w(x) = (Y(x) \oplus Y(x + a)) \oplus (X(x) \wedge z(x))$ (borrow occurs iff $X(x) = 1, X(x+a) = 0$). Writing $c_r$ for the count of $x$ with $D_a(X + 2Y)(x) \equiv r \pmod 4$:
  - Every residue $r \in C_4$ has preimage size $6$ in $B$, so $c_0, c_1, c_2, c_3 \le 6$.
  - For an involution $a$, $D_a(X+2Y)(x+a) = -D_a(X+2Y)(x)$ pairs $1 \leftrightarrow 3$ (forcing $c_1 = c_3$) and maps $0 \to 0$ and $2 \to 2$ in disjoint pairs (forcing $c_0, c_2$ even). Moreover, the preimage of $0 \in C_4$ in $B$ contains $2$ elements of $B[2]$ in both $C_{24}$ ($\{0, 4\} \subset C_8$) and $C_2 \times C_{12}$ ($\{(0,0), (0,1)\}$), forcing $c_0 \le 4$; and in $C_2 \times C_{12}$ the preimage of $2 \in C_4$ contains the remaining $2$ elements $\{(2,0), (2,1)\} \subset B[2]$, forcing $c_2 \le 4$ as well.
  - (*Pure-Python GF(2) acceleration, cross-checked against brute-force C++*): Whenever a non-involution shift has $zc = c_1 + c_3 = 12$, the cap $c_1, c_3 \le 6$ forces $c_3 = 6 \equiv 0 \pmod 2$, giving the exact $\mathbb{F}_2$-linear equation $\sum_{z(x)=1} (Y(x) \oplus Y(x+a) \oplus \mathrm{borrow}(x)) = 0$. Similarly $zc = 8$ forces $c_2 = 6 \equiv 0 \pmod 2$, giving $\sum_{z(x)=0} (Y(x) \oplus Y(x+a)) = 0$. For $C_2 \times C_{12}$ and an involution shift with $zc = 12$, $c_0 = c_2 = 4$ forces exactly $2$ of the $4$ pairs $\{x, x+a\}$ with $z(x)=0$ to have $Y(x) \oplus Y(x+a) = 1$, giving $\sum_{\text{4 pair reps}} (Y(x) \oplus Y(x+a)) = 0 \pmod 2$.

**Stage 3 ($H_8$ lift $Z : A \to \{0, 1\}$).**
- Translation in the high bit of $H_8$ allows setting $Z(0) = 0$.
- For each canonical shift $a$ and each $b \in C_4$, let $M_{a,b} = \{x \in A : D_a(X + 2Y)(x) = b\}$ with $n_{a,b} = |M_{a,b}|$. On $M_{a,b}$, the high difference bit is $Z(x) \oplus Z(x+a) \oplus \mathrm{carry}_{a}(x)$, where $\mathrm{carry}_a(x) = [X(x+a) + 2Y(x+a) < X(x) + 2Y(x)]$ for $H_8 = C_8$ and $0$ for $H_8 = C_4 \times C_2$. Let $c_0, c_1$ be the counts of $0, 1$ in this high difference bit ($c_0 + c_1 = n_{a,b}$).
  - Preimage size in $B$ is $3$, so $c_0, c_1 \le 3$. In particular, whenever $n_{a,b} = 6$, necessarily $c_0 = c_1 = 3$ (odd), yielding an exact $\mathbb{F}_2$-linear equation on $Z$.
  - For an involution $a$:
    - In $C_8$: for $b = 0$, the preimages $0, 4 \in C_8$ are both in $B[2]$, so $c_0, c_1 \le 2$ and both are even (hence $c_1 \equiv 0 \pmod 2$); for $b = 2$, negation in $C_8$ swaps $2 \leftrightarrow 6$, forcing $c_0 = c_1 = n_{a,2}/2$ (hence $c_1 \equiv (n_{a,2}/2) \pmod 2$).
    - In $C_4 \times C_2$: for both $b = 0$ and $b = 2$, both lifts $(b, 0), (b, 1)$ lie in $B[2]$, forcing $c_0, c_1 \le 2$ and both even (hence $c_1 \equiv 0 \pmod 2$).
- Solving the resulting $\mathbb{F}_2$-linear system by Gaussian elimination and testing every solution in the affine solution space against all inequalities leaves **zero** survivors in all four cases!

**Table 2 — Exact Dual-Verified $d = 20 \to |B| = 24$ Counts (Pure Python & C++ Bit-for-Bit Match):**

| Domain $A$ | Target $B$ | Quotient $H_8$ | Binary classes (`bin`) | $H_4$ lifts (`c4`) | $H_8$ lifts (`h8`) | Pure-Python / C++ agreement |
|:---|:---|:---|---:|---:|---:|:---|
| $C_{20}, C_2 \times C_{10}$ | $C_2^2 \times C_6$ | analytic | — | — | 0 | $|B[2]| = 8 > 4$ |
| $C_2 \times C_{10}$ | $C_2 \times C_{12}$ | $C_4 \times C_2$ | 12 | 4 | **0** | Exact match |
| $C_2 \times C_{10}$ | $C_{24}$ | $C_8$ | 37 | 74 | **0** | Exact match |
| $C_{20}$ | $C_2 \times C_{12}$ | $C_4 \times C_2$ | 203 | 468 | **0** | Exact match |
| $C_{20}$ | $C_{24}$ | $C_8$ | 436 | 1,256 | **0** | Exact match |

---

### 5.2 Exact $5$-Block Exhaustive Exclusion for $d = 20 \to |B| \in \{23, 25, 26, 27\}$

Write the domain of order $20$ as $A = C_5 \times H$, where $H = C_4$ (for $A = C_{20}$) or $H = C_2^2$ (for $A = C_2 \times C_{10}$, indexing $H$ by $0, 1, 2, 3$ with bitwise XOR). A map $f : A \to B$ decomposes into $5$ ordered blocks $F_i := (f(i, s))_{s \in H} \in B^4$ ($0 \le i < 5$).

**Soundness of symmetry breaking (`cpp/excl_20_blocks.cpp`).**
Let $\operatorname{Aff}(H) = H \rtimes \operatorname{Aut}(H)$ ($|\operatorname{Aff}(C_4)| = 8$, $|\operatorname{Aff}(C_2^2)| = 4 \cdot |\mathrm{GL}(2, 2)| = 24$) and $\operatorname{Aff}(B) = B \rtimes \operatorname{Aut}(B)$. Every element $(t, \sigma; b_0, \alpha) \in \operatorname{Aff}(H) \times \operatorname{Aff}(B)$ acts on $f : C_5 \times H \to B$ by
$$(\mathcal{T} f)(i, s) := \alpha\big(f(i, \sigma(s) + t) - b_0\big),$$
preserving the d1u property and mapping each block $F_i$ independently by the same action on $B^4$.

1. **Canonical block invariant (`canon_block`).** Fix a total order $0 < 1 < \dots < |B| - 1$ on $B$. For any single block $F = (x_0, x_1, x_2, x_3) \in B^4$, define its canonical signature as the lexicographically least triple in $B^3$ achieved by translating $x_t$ to $0$ ($t \in H$), applying $\sigma \in \operatorname{Aut}(H)$, and applying $\alpha \in \operatorname{Aut}(B)$:
   - For $H = C_4$: $\operatorname{canon}(F) := \min_{t \in C_4,\, \epsilon \in \{\pm 1\},\, \alpha \in \operatorname{Aut}(B)} \big(\alpha(x_{t+2} - x_t),\; \alpha(x_{t+\epsilon} - x_t),\; \alpha(x_{t-\epsilon} - x_t)\big)$.
   - For $H = C_2^2$: $\operatorname{canon}(F) := \min_{t \in C_2^2,\, g \in \mathrm{GL}(2, 2),\, \alpha \in \operatorname{Aut}(B)} \big(\alpha(x_{t \oplus g(1)} - x_t),\; \alpha(x_{t \oplus g(2)} - x_t),\; \alpha(x_{t \oplus g(3)} - x_t)\big)$.
   Because the first coordinate of the triple is always an involution difference $D_{(0, a_{\mathrm{inv}})} f(i, t)$ ($a_{\mathrm{inv}} = 2$ in $C_4$; $a_{\mathrm{inv}} = g(1)$ in $C_2^2$), Lemma 1.2 guarantees it is **never** in $B[2]$, so its $\operatorname{Aut}(B)$-minimum lies in the set `orbit_reps` of $\operatorname{Aut}(B)$-orbit minima of $B \setminus B[2]$. Thus enumerating all valid blocks with leading coordinate in `orbit_reps` and taking `canon_block` covers **100%** of canonical block shapes.

2. **Global normalization of block $0$.** Among the $5$ blocks $F_0, \dots, F_4$ of any d1u map $f$, choose $i_0$ minimizing $\operatorname{canon}(F_i)$. Translating the $C_5$ coordinate by $-i_0$ moves $F_{i_0}$ to index $0$. Applying the $(t, \sigma; x_t, \alpha) \in \operatorname{Aff}(H) \times \operatorname{Aff}(B)$ realizing $\operatorname{canon}(F_{i_0})$ puts block $0$ into canonical form $F_0 = (0, a, k, b)$ (for $C_4$) or $(0, k, a, b)$ (for $C_2^2$) with $\operatorname{canon}(F_0) = (k, a, b)$, and guarantees $\operatorname{canon}(F_b) \ge \operatorname{canon}(F_0)$ for every $b \in \{1, 2, 3, 4\}$. (Notice this relies critically on $\operatorname{Aut}(B)$ being a genuine group—closed under inverses and composition—so that $\operatorname{canon}$ is an exact orbit invariant. In `verify_all.py`, every $\operatorname{Aut}(B)$ table used here is explicitly verified for exact cardinality, bijectivity, homomorphism, and full composition closure: $|C_{23}^\times| = 22$, $|C_{25}^\times| = 20$, $|\mathrm{GL}(2, 5)| = 480$, $|C_{26}^\times| = 12$, $|C_{27}^\times| = 18$, $|\operatorname{Aut}(C_3 \times C_9)| = 108$, $|\mathrm{GL}(3, 3)| = 11{,}232$.)

3. **Residual $C_5^\times$ normalization on $f(1, 0)$.** After fixing block $0$, the four automorphisms $(i, s) \mapsto (c \cdot i, s)$ ($c \in C_5^\times = \{1, 2, 3, 4\}$) of $A = C_5 \times H$ fix block $0$ pointwise and act transitively on the four values $\{f(1, 0), f(2, 0), f(3, 0), f(4, 0)\}$. Choosing $c$ so that $f(1, 0) = \min_{1 \le i \le 4} f(i, 0)$ yields $f(b, 0) \ge f(1, 0)$ for all $b \in \{2, 3, 4\}$ with zero loss of generality.

4. **Exact difference tracking and sound lookahead.** Every nonzero shift $(r, m) \in C_5 \times H$ is tracked modulo negation $(r, m) \sim (-r, -m)$:
   - Intra-block ($r = 0$): for $C_4$, shift $(0, 1)$ is tracked in a $64$-bit mask `s1_m` (including the explicit self-collision check $f(b, 3) - f(b, 2) \ne f(b, 0) - f(b, 3)$ at $s = 3$) and involution $(0, 2)$ is tracked as unordered opposite pairs $\{d, -d\} \subset B \setminus B[2]$ in `inv_m[0]`; for $C_2^2$, the three involutions $(0, 1), (0, 2), (0, 3)$ are tracked as unordered opposite pairs in `inv_m[0..2]`.
   - Inter-block ($r \in \{1, 2\}$, covering $r \in \{3, 4\}$ by negation): for $b > a$, let $r = b - a$. If $r \le 2$, the shift $(a, t) \to (b, s)$ is $(r, s - t)$ with difference $f(b, s) - f(a, t)$; if $r \ge 3$, the reversed shift $(b, s) \to (a, t)$ is $(5 - r, t - s)$ with difference $f(a, t) - f(b, s)$. Bitmasks `sh_m[ri][m]` forbid both collisions with prior blocks and same-step collisions across different $a < b$.
   - Sound lookahead at $(b, 0)$ for $b \ge 3$: `inter_allowed(st, b, s2, FULL)` checks whether at least one candidate remains for $(b, s_2)$ ($s_2 \in \{1, 2, 3\}$) against the **already placed** blocks $0 \le a < b$ alone; because this mask is completely independent of $f(b, 0)$, returning when it is empty is $100\%$ sound.

5. **Validation.** Live positive controls inside `cpp/excl_20_blocks.cpp --pos-ctrl` normalize and rediscover both `C20 -> C31` (`thresh=4317, u1=8, dfs_nodes=33`) and `C2xC10 -> C37` (`thresh=4229, u1=2, dfs_nodes=119`). Additionally, `C20 -> C23` was cross-checked across two independent C++ programs (with lookahead: `1,468,544,905` nodes; without lookahead: `1,513,804,332` nodes; both `found = 0`).

**Table 3 — Complete Exhaustive Exclusion Results for $d = 20$, $|B| \in \{23, 25, 26, 27\}$ (`cpp/excl_20_blocks.cpp`):**

| Target $B$ | $|\operatorname{Aut}(B)|$ | Domain $A$ | Canonical shapes | Root tasks | DFS nodes visited | Wall time (multi-core) | Solutions |
|:---|---:|:---|---:|---:|---:|---:|---:|
| $C_{23}$ | 22 | $C_2 \times C_{10}$ | 15 | 345 | 417,558,739 | 2.97s | **0** |
| $C_{23}$ | 22 | $C_{20}$ | 50 | 1,150 | 1,468,544,905 | 1.87s | **0** |
| $C_5^2$ | 480 | $C_2 \times C_{10}$ | 3 | 75 | 573,221,859 | 11.94s | **0** |
| $C_5^2$ | 480 | $C_{20}$ | 7 | 175 | 1,249,493,738 | 6.49s | **0** |
| $C_{25}$ | 20 | $C_2 \times C_{10}$ | 22 | 550 | 3,509,192,622 | 21.97s | **0** |
| $C_{25}$ | 20 | $C_{20}$ | 74 | 1,850 | 12,843,765,235 | 14.49s | **0** |
| $C_{26}$ | 12 | $C_2 \times C_{10}$ | 33 | 858 | 5,581,824,306 | 27.06s | **0** |
| $C_{26}$ | 12 | $C_{20}$ | 127 | 3,302 | 41,080,831,590 | 98.82s | **0** |
| $C_3^3$ | 11,232 | $C_2 \times C_{10}$ | 2 | 54 | 3,985,200,139 | 84.09s | **0** |
| $C_3^3$ | 11,232 | $C_{20}$ | 3 | 81 | 6,146,973,413 | 61.47s | **0** |
| $C_3 \times C_9$ | 108 | $C_2 \times C_{10}$ | 14 | 378 | 9,119,275,054 | 96.04s | **0** |
| $C_3 \times C_9$ | 108 | $C_{20}$ | 34 | 918 | 31,743,341,495 | 113.59s | **0** |
| $C_{27}$ | 18 | $C_2 \times C_{10}$ | 34 | 918 | 27,519,028,021 | 68.74s | **0** |
| $C_{27}$ | 18 | $C_{20}$ | 108 | 2,916 | 101,903,103,687 | 291.44s | **0** |

Combined with Section 5.1 ($|B| = 24$), this exhausts every abelian pair $(A, B)$ with $|A| = 20$ and $|B| \le 27$, proving **$N(20) \ge 28$**.

---

### 5.3 Exact $7$-Block Exhaustive Exclusion for $d = 21 \to |B| \in \{25, 26\}$ and $C_3^3$

For $d = 21$, $A = C_{21} \cong C_7 \times C_3$ is unique up to isomorphism. Decompose $f : C_7 \times C_3 \to B$ into $7$ ordered triples $F_i = (f(i, 0), f(i, 1), f(i, 2)) \in B^3$ ($0 \le i < 7$).

**Soundness of symmetry breaking (`cpp/excl_21_blocks.cpp`).**
1. **Canonical block invariant.** Notice $\operatorname{Aff}(C_3) = C_3 \rtimes C_3^\times \cong S_3$ acts as all $6$ permutations of $\{0, 1, 2\}$. For any triple $F = (x_0, x_1, x_2) \in B^3$, define
   $$\operatorname{canon}(F) := \min_{\pi \in S_3,\, \alpha \in \operatorname{Aut}(B)} \big(\alpha(x_{\pi(1)} - x_{\pi(0)}),\; \alpha(x_{\pi(2)} - x_{\pi(0)})\big).$$
   By $C_7$-translation and $\operatorname{Aff}(C_3) \times \operatorname{Aff}(B)$, we place a block of minimal $\operatorname{canon}$ at index $0$ in canonical form $F_0 = (0, y_1, y_2)$ and require $\operatorname{canon}(F_b) \ge \operatorname{canon}(F_0)$ for all $b \in \{1, \dots, 6\}$.
2. **Residual $C_7^\times \times \operatorname{Stab}(\{y_1, y_2\})$ symmetry.** Let
   $$G_0 := \{\alpha \in \operatorname{Aut}(B) : (\alpha(y_1), \alpha(y_2)) \in \{(y_1, y_2),\, (y_2, y_1)\}\}$$
   be the setwise stabilizer of $\{y_1, y_2\}$ in $\operatorname{Aut}(B)$ (a subgroup of $\operatorname{Aut}(B)$, verified in `verify_all.py`). Every $\alpha \in G_0$ lifts to a genuine domain–target symmetry fixing block $0$ identically: if $\alpha(y_1) = y_1, \alpha(y_2) = y_2$, pair $\alpha$ with $(i, s) \mapsto (c \cdot i, s)$; if $\alpha(y_1) = y_2, \alpha(y_2) = y_1$, pair $\alpha$ with $(i, s) \mapsto (c \cdot i, -s)$ (which fixes $s = 0$ and swaps $s = 1 \leftrightarrow 2$, leaving $(0, y_1, y_2)$ fixed!). In both cases, the $6$-tuple $(f(1, 0), \dots, f(6, 0))$ transforms by $u \mapsto \alpha(u)$ composed with the transitive action of $c \in C_7^\times$. Defining $\operatorname{min\_stab}(u) := \min_{\alpha \in G_0} \alpha(u)$, we may choose $(c, \alpha) \in C_7^\times \times G_0$ so that $u_1 := f(1, 0)$ achieves $\min_{1 \le i \le 6} \operatorname{min\_stab}(f(i, 0))$. This enforces simultaneously:
   - $u_1 = \operatorname{min\_stab}(u_1)$, and
   - $\operatorname{min\_stab}(f(b, 0)) \ge u_1$ for all $b \in \{2, \dots, 6\}$ (forbidding every $v \in B$ with $\operatorname{min\_stab}(v) < u_1$ at $(b, 0)$).
3. **Exact tracking, lookahead, and validation.** Nonzero shifts $(r, m) \in C_7 \times C_3$ are tracked modulo negation: intra-block shift $(0, 1)$ in `s1_m` (including explicit self-collision check $f(b, 2) - f(b, 1) \ne f(b, 0) - f(b, 2)$ at $s = 2$) and inter-block shifts $r \in \{1, 2, 3\}$ (covering $r \in \{4, 5, 6\}$ by negation) in `sh_m[0..2][0..2]`, with sound inter-block lookahead at $(b, 0)$ for $b \ge 4$. Live positive control `cpp/excl_21_blocks.cpp --pos-ctrl` rediscovers `C21 -> C31` (`thresh=1, u1=12, dfs_nodes=63`), and `C21 -> C23` independently reproduces the baseline exclusion (`3,102,459,618` nodes with stabilizer + lookahead; `3,199,105,330` nodes without; both `found = 0`).

**Table 4 — Complete Exhaustive Exclusion Results for $d = 21$ (`cpp/excl_21_blocks.cpp`):**

| Target $B$ | $|\operatorname{Aut}(B)|$ | Canonical shapes | Depth-2 root tasks | DFS nodes visited | Wall time (multi-core) | Solutions | Status |
|:---|---:|---:|---:|---:|---:|---:|:---|
| $C_{23}$ | 22 | 4 | 1,840 | 3,102,459,618 | 2.90s | **0** | Reproduces `#3543` |
| $C_5^2$ | 480 | 2 | 462 | 12,090,343,113 | 12.04s | **0** | **New exclusion** |
| $C_{25}$ | 20 | 6 | 2,948 | 27,851,091,169 | 40.02s | **0** | **New exclusion** |
| $C_{26}$ | 12 | 10 | 5,980 | 108,751,895,784 | 181.64s | **0** | **New exclusion** |
| $C_3^3$ | 11,232 | 2 | 264 | 75,233,264,066 | 123.87s | **0** | **New (partial at 27)** |

Because $C_5^2$ and $C_{25}$ are the only abelian groups of order $25$ and $C_{26}$ is the unique abelian group of order $26$, this proves **$N(21) \ge 27$** (and leaves only $C_3 \times C_9$ and $C_{27}$ open at order $27$).

---

## 6. Updated Summary of Bounds and Remaining Open Questions

| Dimension $d$ | Prior interval (`#3543` / `#3243` / MG / RS) | **New certified interval** | Key advance |
|---:|:---|:---|:---|
| 20 | $23 \le N(20) \le 31$ | **$28 \le N(20) \le 31$** | Thm 4 (+ non-cyclic witness $C_2 \times C_{10} \to C_{37}$) |
| 21 | $25 \le N(21) \le 31$ | **$27 \le N(21) \le 31$** | Thm 4 (+ $C_3^3$ excluded at order $27$) |
| 34 | $36 \le N(34) \le 79$ | **$36 \le N(34) \le 74$** | Thm 2 ($C_2 \times C_{37}$; also cyclic $C_{75}$) |
| 38 | $40 \le N(38) \le 97$ | **$40 \le N(38) \le 82$** | Thm 2 ($C_2 \times C_{41}$; also cyclic $C_{95}$) |
| 44, 56, 68, 84, $\dots$ | $d + 2 \le N(d)$ | **$d + 3 \le N(d)$** | Thm 1 Cor. 1.1 (all non-square $d \equiv 0 \pmod 4$) |
| 76 | $78 \le N(76) \le 229$ | **$79 \le N(76) \le 162$** | Thm 1 Cor. 1.1 + Thm 2 ($C_2 \times \mathbb{F}_{81}^+$) |
| 92 | $94 \le N(92) \le 277$ | **$95 \le N(92) \le 194$** | Thm 1 Cor. 1.1 + Thm 2 ($C_2 \times C_{97}$) |
| 94 | $96 \le N(94) \le 283$ | **$96 \le N(94) \le 194$** | Thm 2 ($C_2 \times C_{97}$) |
| 104 | $106 \le N(104) \le 309$ | **$107 \le N(104) \le 226$** | Thm 1 Cor. 1.1 + Thm 2 ($C_2 \times C_{113}$) |
| 110, 118, 122 | $d + 2 \le N(d) \le \min(\text{MG}, \text{RS})$ | **$N \le 226, 242, 250$** | Thm 2 ($q = 113, 121, 125$) |
| 114, 154, 182, 186, 230 | $d + 2 \le N(d)$ | **$d + 3 \le N(d)$** | Thm 1 Cor. 1.2 (cyclotomic $p \equiv -1 \pmod{2^k}$) |
| 115, 117, 123 (odd) | $d + 2 \le N(d) \le 254$ | **$N \le 242, 242, 250$** | Thm 2 (non-prime odd $q = 121, 125$) |
| Density $1$ of even $d$ | $d + 2 \le N(d) \le (3 + o(1))d$ | **$d + 3 \le N(d) \le (2 + o(1))d$** | Thm 1 Cor. 1.3 + Thm 2 Cor. 2.3 |

**Open problems highlighted by this work:**
1. Settle $N(20)$ (only $|B| \in \{28, 29, 30\}$ remain) and $N(21)$ (only $C_3 \times C_9, C_{27}$ at order $27$ and $|B| \in \{28, 29, 30\}$ remain).
2. Determine whether $N(d) < C(d)$ ever occurs for any non-squarefree $d$ (our Proposition 3 shows non-cyclic $2$-rank forbids antiperiodic maps, which may instead push non-cyclic minima *above* $C(d)$ in small even dimensions).
3. Close the asymptotic gap between $N(d) \ge d + 3$ (density $1$ of even $d$) and $N(d) \le (2 + o(1))d$ (density $1$ of all $d$): does $\limsup_{d \to \infty} N(d)/d = 1$ or $> 1$?

---

## References

1. A. Roy and A. J. Scott, *Weighted complex projective 2-designs from bases: optimal state determination by orthogonal measurements*, J. Math. Phys. **48**, 072110 (2007), [arXiv:quant-ph/0703025](https://arxiv.org/abs/quant-ph/0703025).
2. G. McConnell and D. Gross, *Efficient 2-designs from bases exist*, Quantum Inf. Comput. **8**, 734–740 (2008), [arXiv:0710.1502](https://arxiv.org/abs/0710.1502).
3. A. Blokhuis, D. Jungnickel, and B. Schmidt, *Proof of the prime power conjecture for projective planes of order $n$ with Abelian collineation groups of order $n^2$*, Proc. Amer. Math. Soc. **130**, 1473–1476 (2002), [doi:10.1090/S0002-9939-01-06388-2](https://doi.org/10.1090/S0002-9939-01-06388-2).
4. I. Rubio and J. Torres, *Circular Costas maps: a multidimensional analog of circular Costas sequences*, [arXiv:2210.16661](https://arxiv.org/abs/2210.16661).
5. Physics Commons problem PC-90413 ([issue #3543](https://github.com/OpenRSI-Foundation/physics-commons/issues/3543)) and pinned baseline package (`hmyuuu/OP`, commit `c69c0c2ad698e907a82ca092f3fd0a089de5f190`), together with [issue #3041](https://github.com/OpenRSI-Foundation/physics-commons/issues/3041), [issue #3243](https://github.com/OpenRSI-Foundation/physics-commons/issues/3243), and [review #3301](https://github.com/OpenRSI-Foundation/physics-commons/issues/3301).
