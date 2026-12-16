# PC-1734 · Single-round CSS syndrome extraction on a grid

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1734) · Finite-dimensional fault-tolerant layouts for high-rate quantum LDPC codes with few or no long-range gates

## Scope

`verify.py` checks **single-round converse certificates** for a fixed positive-CSS check set and data placement on a rectangular 2D grid with optional fixed extra links. The target is the full nondestructive syndrome instrument on arbitrary inputs, with a classical syndrome label and the data returned to their original sites. The implemented channel must be trace preserving, including all outcomes. The depth budget applies to every branch. Local processing, local noise and classical communication are free. Each two-site layer is an adaptive matching. Initial nonlocal resources are limited to the listed prepaid Bell pairs.

The output bounds exact depth from below and gives a lower bound on half the diamond norm error at a tested depth. The certificate leaves open the fault-tolerant layout problem, repeated-round and decoder performance, noise thresholds, and bounds uniform over placements or code families. The demonstration uses a dispersed constant-distance code.

## Prior results and contribution

Chia-Tung Chu, [*The Intrinsic Cost of Quantum Syndrome Extraction*](https://arxiv.org/abs/2609.39705v2) (arXiv:2609.39705v2, 5 October 2026) gives the intrinsic cut cost and its $\mathbb F_2$ rank formula (Section 3.1, Lemma 3.2), the flat Bell-probe projector spectrum (Lemma 3.4), and exact weighted-cut certificates with dual vertex prices, checked using exact arithmetic and binary elimination (Appendix F.1, Proposition F.1). Chu also gives the crossing-resource and shared Bell-pair accounting (Remark 3.6 and Theorem 3.8), the approximate single-cut bound (Corollary 3.9), and the common syndrome-conditioned projector $E$ for half-diamond distance (Appendix A.4, Eqs. (A.30) and (A.33)–(A.35)).

Without prepaid Bell pairs, `exact_depth_lower` is the positive-CSS, 2D-grid special case of Chu's Proposition F.1, with the gate capacity absorbed into the vertex prices. The contribution here is to combine Chu's weighted-cut pricing and cut-independent test $E$ with prepaid Bell pairs through a **branch-dependent deficit**, yielding an approximate multi-cut half-diamond bound and a standalone verifier for it.

## Why the bound holds

Write $c$ for the gate capacity. Each permitted Kraus operator is a sum of at most $2^c$ product operators. A general two-qubit gate has $c=2$, while $c=1$ requires a Kraus representation with this bound for every Kraus operator. For each cut $i$ the checker computes Chu's $\chi_i$ from restricted binary check ranks and counts the crossing prepaid pairs $e_i$ with multiplicity. With weights $w_i>0$ and nonnegative vertex prices $y_v$, set

$$
W=\sum_i w_i,\quad L=\sum_i w_i(\chi_i-e_i),\quad B=\sum_v y_v.
$$

The checker enforces $y_u+y_v\ge c\sum_{i:uv\text{ crosses }i}w_i$ for every allowed edge. Thus a matching costs at most $B$. If $t_i(b)$ counts crossings of cut $i$ on a complete Kraus branch $b$ of depth at most $d$, then

$$
\sum_i w_i\big(\chi_i-e_i-c\,t_i(b)\big)\ge L-dB.
$$

For any accepted integer $1\le g\le\lceil (L-dB)/W\rceil$, some cut on **each** branch has integer deficit at least $g$. Which cut witnesses this can depend on $b$.

Feed the instrument a local data–reference Bell pair at every data site. Refine discarded local systems into pure branches. On the deficient cut the normalized branch has Schmidt rank at most $2^{e_i+c\,t_i(b)}$. Its ideal target for the reported feasible label $s$ is the normalized vectorization $\phi_s$ of the syndrome projector. Chu's flat spectrum gives squared overlap at most $2^{-g}$ by projecting $\phi_s$ onto the branch's local Schmidt support. The same test

$$
E=\sum_{s\ \mathrm{feasible}} |s\rangle\langle s|\otimes |\phi_s\rangle\langle\phi_s|
$$

works for every cut. Impossible labels contribute zero. Averaging over all branches gives pass probability at most $2^{-g}$, while the ideal channel passes with probability one. This difference lower-bounds half the diamond norm of the channel difference by $1-2^{-g}$. Exact implementation requires $d\ge\lceil L/B\rceil$ for $B>0$. Rejection is inconclusive.

## Reproduce

Use Python 3.12 without external packages. The [verifier](verify.py) documents the input limits. Run the following from this directory.

```sh
sha256sum -c SHA256SUMS
python3 -I verify.py --self-test
python3 -IO verify.py --self-test
python3 -I verify.py --example > sample.json
cmp sample.json example.json
python3 -I verify.py example.json
python3 -IO verify.py example.json
```

The 12 by 12 example interleaves 36 copies of the [[4,2,2]] code and encodes 72 qubits. At depth five, each of the 22 axial cuts considered separately has at most 72 units of demand and a matching of 12 crossing edges, giving a separate capacity of $5\cdot 2\cdot 12=120$. None of those single-cut bounds excludes depth five. Joint pricing gives $W=22$, $L=864$ and $B=144$, hence $g=\lceil144/22\rceil=7$ and half-diamond error at least $127/128$. One prepaid pair between opposite corners crosses every cut, reducing $L$ to 842 and giving $g=6$, or $63/64$. In a separate test, an extra corner-to-corner gate link gives $B=186$ and $63/64$ at depth four without a prepaid pair.

The [test output](check_output.txt) includes the [example](example.json), rank-two and redundant-check controls, seven additional grid sizes and thirteen internal rejections. The last three command-line checks use temporary files containing `{}`, a single opening brace, and the example with an extra field. Each must exit with status 1. See [trace.txt](trace.txt) for dated excerpts and revision notes.

## Related work and problem context

- [Physics Commons #372](https://github.com/OpenRSI-Foundation/physics-commons/issues/372) studies noisy interfaces.
- [Opportunities and Challenges in Fault-Tolerant Quantum Computation](https://arxiv.org/abs/2210.15844)
- [Toward a 2D Local Implementation of Quantum LDPC Codes](https://arxiv.org/abs/2404.17676)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
