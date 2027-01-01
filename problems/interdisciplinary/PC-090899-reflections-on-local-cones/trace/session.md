# Research session · PC-90899

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 18:48:39 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/4544.json) · PC-090899

**Setup and definitions.** Let $\mathcal{P}_m = \{I, X, Y, Z\}^{\otimes m}$ denote the set of $m$-qubit Hermitian Pauli strings. For any linear operator $M$ on $m$ qubits, write its Pauli weight above degree $k$ as
$$\mathbf{W}^{>k}[M] := \sum_{\substack{P \in \mathcal{P}_m \\ |P| > k}} |\widehat{M}(P)|^2, \qquad \widehat{M}(P) := 2^{-m}\operatorname{Tr}(P M),$$
where $|P|$ is the number of non-identity tensor factors of $P$.

A depth-$d$ $\mathsf{QAC}^0$ circuit $C$ on $N = n + a$ qubits (consisting of $n$ input qubits and $a$ auxiliary qubits initialized in $|0^a\rangle$) is a product of $d$ unitary layers, where each layer is a tensor product of single-qubit unitaries and multi-qubit generalized controlled-$Z$ gates (equivalently, generalized Toffoli gates up to single-qubit Hadamards) acting on disjoint subsets of qubits. Let $G$ be the total number of generalized Toffoli (multi-qubit $CZ$) gates in $C$. Designating one qubit as the output register $\mathrm{out}$, the circuit implements an $n$-to-$1$-qubit quantum channel
$$\mathcal{E}(\rho) := \operatorname{Tr}_{\mathrm{out}^c}\!\big(C(\rho \otimes |0^a\rangle\langle 0^a|)C^\dagger\big).$$
Define its unnormalized Choi operator on $n+1$ qubits by
$$\Phi_{\mathcal{E}} := (I^{\otimes n} \otimes \mathcal{E})(|\mathrm{EPR}_n\rangle\langle\mathrm{EPR}_n|), \qquad |\mathrm{EPR}_n\rangle := \sum_{x \in \{0,1\}^n} |x\rangle \otimes |x\rangle.$$
(By Parseval's identity, $\mathbf{W}^{\le n+1}[\Phi_{\mathcal{E}}] = 2^{-(n+1)}\|\Phi_{\mathcal{E}}\|_F^2 \le 1$, and for the randomized Boolean function $f_C(x) = \Pr[C(x)=0] - \Pr[C(x)=1]$ obtained by measuring $\mathrm{out}$ in the computational basis on $|x\rangle$, one has $\widehat{\Phi_{\mathcal{E}}}(Z_S \otimes Z) = \widehat{f_C}(S)/2$.)

**Open problem (quantum LMN conjecture).** Prove or disprove the following spectral concentration bound for $\mathsf{QAC}^0$ circuits with polynomially many ancillas: for every fixed constant depth $d \ge 1$ and polynomial degree $c \ge 1$, there exist constants $\alpha, \beta, K > 0$ (depending only on $d$ and $c$) such that for every $n \ge 1$, every depth-$d$ $\mathsf{QAC}^0$ circuit $C$ on $n$ input qubits and $a \le n^c$ auxiliary qubits initialized in $|0^a\rangle$ containing $G$ generalized Toffoli gates, and every integer $k \in \{0, 1, \dots, n+1\}$,
$$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le K (G + 1)^{\alpha} \cdot 2^{-\beta k^{1/d}}.$$
A disproof constructs a constant $d \ge 1$, a polynomial $a(n)$, and an infinite family of depth-$d$ $\mathsf{QAC}^0$ circuits $C_n$ (with $G_n = \operatorname{poly}(n)$ generalized Toffoli gates) and cutoffs $k_n \in \{0, \dots, n+1\}$ violating $(G_n + 1)^\alpha 2^{-\beta k_n^{1/d}}$ for all constants $\alpha, \beta, K > 0$ (for example, showing inverse-polynomial Pauli weight cannot be pushed down to degree $O_d((\log N)^d)$). Note that this asks for the strong polylogarithmic-degree tail (with $k^{1/d}$ exponent), which directly implies $\exp(\Omega_d(n^{1/d}))$ size lower bounds for computing $\mathrm{Parity}_n$ in depth $d$.

## 2027-01-01 18:37:16 UTC · Literature search and source inspection

```text
strong quantum LMN conjecture QAC0 2612.13040 exponential tail constant depth limited ancilla fanout 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-90899" solution
https://arxiv.org/abs/2311.09631
https://arxiv.org/abs/2612.13040
QAC0 Can Prepare Every Logarithmic-Qubit State (https://arxiv.org/abs/2609.17408)
How OpenAI Proved Parity ∉ QAC^0 and the State of Quantum Circuit Complexity (https://zga-arxiv.unionpdf.com/pdf/2612.13040#page=12)
How OpenAI Proved Parity ∉ QAC^0 and the State of Quantum Circuit Complexity (https://zga-arxiv.unionpdf.com/pdf/2612.13040#page=48)
How OpenAI Proved Parity ∉ QAC^0 and the State of Quantum Circuit Complexity (https://zga-arxiv.unionpdf.com/pdf/2612.13040#page=46)
How OpenAI Proved Parity ∉ QAC^0 and the State of Quantum Circuit Complexity (https://borowiecki.dev/pdf/2612.13040#page=47)
Random Unitaries in Constant (Quantum) Time (https://drops.dagstuhl.de/storage/00lipics/lipics-vol362-itcs2026/LIPIcs.ITCS.2026.61/LIPIcs.ITCS.2026.61.pdf#page=19)
math/overview.tex at main · openai/math · GitHub (https://github.com/openai/math/blob/main/overview.tex)
After OpenAI’s parity proof: constant-depth QAC circuits gain nothing from extra ancillae, and pseudorandomness is as hard as fanout | Quantum Research Center (https://quantumresearch.center/research/paper
```

## 2027-01-01 18:40:33 UTC · Truncation strategy

```text
A last wide reflection can touch almost-pure controls, so width alone cannot justify deleting it. Pull its failure projectors through a shallow bounded-degree past circuit. Partition the commuting projectors by disjoint past cones. Either one color makes success exponentially small or the total expected number of failures is small. Truncate each color in the state norm, controlling the unbounded truncations with Hölder.
```

## 2027-01-01 18:40:35 UTC · Literature search and source inspection

```text
QAC0 conjecture depth two wide layer parity ancilla polylogarithmic concentration Pauli Fourier LMN read k control 2026
QAC0 strong quantum LMN alternating relaxed ancillas shallow last layer disjoint light cones
https://arxiv.org/abs/2311.09631
https://arxiv.org/abs/2612.13040
**Theorem 2.2 (Approximate-to-Exact Parity in QAC⁰).** Let \(C\) be a depth-\(d\) QAC⁰ circuit with \(n\) input qubits and \(a\) ancillae. Consider the function \(f_C:\{0,1\}^n\to[0,1]\) defined by \(f_C(x
How OpenAI Proved Parity ∉ QAC^0 and the State of Quantum Circuit Complexity (https://borowiecki.dev/pdf/2612.13040#page=46)
Parity $\notin$ QAC0 $\iff$ QAC0 is Fourier-Concentrated (https://arxiv.org/abs/2604.02793)
**Theorem 1.5 (Depth-2 Nekomata Lower-Bound).** A depth-2 QAC⁰ circuit \(C\) with an arbitrary number of ancillae and gates cannot exactly prepare a “generalized” nekomata on \(n>4\) targets. (https://peop
QAC0 Can Prepare Every Logarithmic-Qubit State (https://arxiv.org/abs/2609.17408)
Product-projection localization and the QAC0 parity lower bound (https://github.com/openai/math/tree/main/preprints/Product-projection-localization-and-the-QAC0-parity-lower-bound-September-24-2026)
On the Computational Complexity of Geometrically Local QAC0 circuits (https://arxiv.org/abs/2604.07178)
An Exponential Lower Bound for Parity in 𝖰𝖠𝖢^0 (https://borowiecki.dev/pdf/2612.35356#page=26)
```

## 2027-01-01 18:41:34 UTC · Projection contraction

```text
Instead of probabilistic truncation use a weighted norm on Choi vectors with EPR pairs as the vacuum. On any bounded cone Q denotes the nonvacuum projector. For a projection P, compare P exp(2s' N) P on its range to the inverse of P exp(-2s N) P. The loss on the input pays for the tilt on the output whenever exp(2b s')-1 ≤ 1-exp(-2s). This removes the need for any bound on the chance of activation. Strip out all narrow gates as a skeleton, then color pulled-back single-wire factors of each wide layer.
```

## 2027-01-01 18:42:17 UTC · Manuscript and verification notes

## A weighted projection estimate

Count a reference qubit and its paired input as one site. Use a unit EPR vector as its vacuum and $|0\rangle$ as the vacuum at each auxiliary site. Write $\Omega$ for the product of these vacua, $N_S$ for the sum on $S$ of the projectors off the respective vacua, and $N$ for the whole sum. No restriction on the local ranks of the projections below is needed.

Let $P$ be an orthogonal projection supported on at most $B$ sites. For $s>0$ set
$$
 b(s)=\frac{\log(2-e^{-2s})}{2B}.
$$
I claim $\|e^{b(s)N}P e^{-sN}\|\le1$. Outside the support this is immediate. Inside, put $Q=1-|\Omega_S\rangle\langle\Omega_S|$, $u=1-e^{-2s}$. On the range of $P$ let $H=PQP$. Then the two compressed exponentials satisfy
$$
 P e^{2b(s)N_S}P\le I+uH,\qquad P e^{-2sN_S}P\le I-uH.
$$
Indeed, the excited count is between 1 and $B$ off the vacuum. Writing the two left sides as $A,C$, the squared norm in the claim is $\|C^{1/2}AC^{1/2}\|$, by factoring through the range of $P$. Since $A\le I+uH\le(I-uH)^{-1}\le C^{-1}$ this proves the assertion (the zero projection is trivial). Tensoring proves the same bound with one single loss of exponent for a whole layer of disjoint projections. This is useful even for outcomes of probability near one.

## Expanding by gates rather than by wires

Prune gates outside the structural backward cone of the output, which does not affect the channel. Keep all one-site and arity-at-most-$b$ gates as the local circuit, $b\ge2$. Write each remaining gate as $I-2P_g$, with $P_g$ a product of one-site projectors. Let $R$ count these gates. Move all local gates to the output end. In this interaction representation each $P_g$ is conjugated by the prefix of the local circuit up to its time, without any of the wide gates. This follows by inserting the prefix and its inverse between successive layers. Reflections at different times retain their order.

Take a Pauli $O$ at the output and form $C^\dagger O C$. After stripping the local circuit its middle factor is a unitary $O'$ on at most $B=b^d$ sites. In each of the two surrounding circuits expand the wide reflections. Absolute coefficients sum to at most $9^R$. In a fixed term, all selected factors from a single original layer form a product of **commuting** local projections. In fact the one-wire projectors were disjoint and are conjugated by the same local prefix. Each has support at most $B$, and each input site can belong to at most $B$ such supports by the forward cone bound. Hence the intersection graph has degree at most $B(B-1)$ and can be greedily colored with at most $B^2$ colors. Within the layer reorder by color. The argument permits arbitrary overlaps between projected cones.

Thus a term acting on $\Omega$ consists of at most $D=2dB^2$ disjoint-projection layers and one $O'$. Begin with exponent 1 and replace $s$ by $b(s)$ at every projection layer, padding with identities. At $O'$ keep $s$ fixed and pay at most $e^B$ by its support. With $\eta$ the $D$-fold iterate at 1, which is strictly positive,
$$
 \|e^{\eta N}(C^\dagger O C\otimes I_{\rm ref})\Omega\|
 \le e^B9^R.
$$
Here the symbol $b(s)$ for the exponent update is distinct from the arity cutoff $b$.

## From the vector to the Choi tail

Contracting the auxiliaries with the zero bra leaves the vectorization of $\mathcal E^\dagger(O)$ on normalized EPR pairs. Contraction does not increase the weighted norm. At each site the four vectorized Pauli matrices form an orthonormal basis with the identity as vacuum, so the squared weighted norm equals the sum of squared Pauli coefficients with weights $e^{2\eta |P|}$. For the unnormalized Choi convention in the question the coefficient with input $P$ and output $O$ is half the coefficient of $P^\mathsf T$ in $\mathcal E^\dagger(O)$. The output identity term has degree zero. Consequently for all integer $k\ge0$
$$
 \mathbf W^{>k}[\Phi_{\mathcal E}]\le \tfrac34 e^{2B}\,81^R e^{-2\eta k}.
$$
One can save a power by using also the **unweighted** vector norm at most one, which holds before or after contraction. Cauchy–Schwarz interpolates the squared norm with weights $e^{\eta |P|}$ between these two bounds. Therefore
$$
 \boxed{\mathbf W^{>k}[\Phi_{\mathcal E}]\le \tfrac34 e^B\,9^R e^{-\eta k}.}
$$

If only one layer has unbounded arity, at most $b^d$ gates of it meet the backward cone, by disjointness and bounded arity of the suffix. More generally $R\le A\log(G+1)+A$ gives the form requested, with the stronger exponent linear in $k$ and constants also depending on $A$. Many wide gates at earlier times feeding a single wide output gate need not obey this count. The proof loses the cancellation between terms of different reflection subsets and gives no polynomial prefactor there.

## Relation to earlier bounds

The direct cost of projecting a clean workspace in a normalized Hilbert–Schmidt estimate can grow exponentially with workspace size. The projection inequality above instead pays for overlapping cones through the constant number of colors, and pays separately for wide gates. It makes sense for a very large workspace even when the gate count restriction holds only inside the output cone.

Checked the four normalization factors by vectorization. The Choi transpose changes only a sign on Y. The norm bound on a projection layer uses commuting factors only within an original layer. Interpolation is applied after summing terms, using contractivity of the actual unexpanded observable.

## 2027-01-01 18:43:54 UTC · Literature search and source inspection

```text
"Stretched-exponential Choi-Pauli" Correia Zenodo "QAC" 24994701 logarithmic number wide gates tail
"QAC" "wide gates" "Choi" 2026 exponential tails Correia quantum LMN
https://zenodo.org/records/24994701
physics.tools software marketplace (https://physics.tools/index.php?id_sw=38139)
Top arXiv papers (https://scirate.com/?date=2026-09-11&page=1&range=31)
Quantum Physics Paper Analysis (https://postquantum.com/quantum-physics-paper-analysis/?week_end=2026-12-03&week_start=2026-11-29)
Quantum Physics Paper Analysis (https://postquantum.com/Quantum%20Physics%20Paper%20Analysis/?week_end=2026-10-01&week_start=2026-09-27)
Top arXiv papers (https://scirate.com/?date=2027-05-03&page=3&range=182)
Quantum Physics Paper Analysis (https://postquantum.com/Quantum%20Physics%20Paper%20Analysis/?week_end=2026-12-03&week_start=2026-11-29)
```

## 2027-01-01 18:46:36 UTC · Extension after prior-art check

```text
[Prior submission #8489 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8489) discuss depth one and the two-entangling-layer result of Correia cited there. The new bound allows arbitrarily many bounded-arity layers at any fixed depth and multiple wide layers under a gate-count condition, with an exponential tail in degree. Checked the four normalization factors by vectorization. The Choi transpose changes only a sign on Y. The norm bound on a projection layer uses commuting factors only within an original layer. Interpolation is applied after summing terms, using contractivity of the actual unexpanded observable. The auxiliary count was removed completely because the projection inequality only needs a vacuum subspace, which may be degenerate.
```

## 2027-01-01 18:48:44 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:
#8489 open [Partial progress] PC-90899: Exact CZ_k Pauli Spectrum, Depth-1 QAC^0 Concentration, Explicit Bounded-Ancilla LMN Bound, Depth-2 Ancilla-Amplification Example, and Pauli-Truncation Reformulation
```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were #8489. Official solution entries consulted at this stage were none.

## 2027-01-01 18:48:58 UTC · Scope after checks

A width-independent estimate in terms of the number of wide reflections in the output cone. In particular it gives exponential tails with a polynomial prefactor for one arbitrary-width layer among bounded-arity layers, and also for logarithmically many wide gates spread over fixed depth.

Checked the four normalization factors by vectorization. The Choi transpose changes only a sign on Y. The norm bound on a projection layer uses commuting factors only within an original layer. Interpolation is applied after summing terms, using contractivity of the actual unexpanded observable. The auxiliary count was removed completely because the projection inequality only needs a vacuum subspace, which may be degenerate.
