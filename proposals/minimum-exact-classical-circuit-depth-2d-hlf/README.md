# Exact worst-case Boolean depth for the vector-output 2D hidden linear function

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3693](https://github.com/OpenRSI-Foundation/physics-commons/issues/3693) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/5c8c269b12f8626a6f707038a2f8e8142522ea51/proposals/minimum-exact-classical-circuit-depth-2d-hlf)

## Question

Let $G = (V, E)$ be an $R \times C$ planar grid graph with $n = |V| = RC$ vertices, $m = |E| = R(C-1) + C(R-1)$ nearest-neighbor edges, and $s := n + m$ binary input bits specifying a symmetric grid-supported matrix $A \in \{0, 1\}^{n \times n}$ with diagonal entries $A_{vv} = d_v \in \{0, 1\}$, off-diagonal edge entries $A_{uv} = A_{vu} = a_{\{u,v\}} \in \{0, 1\}$ for $\{u, v\} \in E$, and $A_{uv} = 0$ otherwise. Define the $\mathbb{Z}_4$-valued quadratic form
$$q_A(x) := x^T A x = \sum_{v \in V} d_v x_v + 2 \sum_{\{u,v\} \in E} a_{\{u,v\}} x_u x_v \pmod 4, \qquad x \in \{0, 1\}^n.$$
On the binary kernel $\mathcal{L}_A := \{x \in \{0, 1\}^n : A x \equiv 0 \pmod 2\}$, $q_A(x)$ is always even and $x \mapsto \frac{1}{2} q_A(x) \bmod 2$ is $\mathbb{F}_2$-linear, so there always exists at least one bitstring $z \in \{0, 1\}^n$ satisfying
$$x^T A x \equiv 2\,(z \cdot x) \pmod 4 \qquad \forall\, x \in \mathcal{L}_A.$$
This search relation is the **2D Hidden Linear Function (2D HLF)** problem introduced by Bravyi, Gosset, and König (*Science* **362**, 308–311, 2018; `arXiv:1704.00690`).

Consider deterministic classical Boolean circuits $C : \{0, 1\}^s \to \{0, 1\}^n$ built from arbitrary two-input, one-output Boolean gates (all $16$ truth tables permitted, unrestricted fan-out, inputs and constants at depth $0$, and unary NOT/copy operations adding $0$ to depth and gate count; any gate depending essentially on both inputs adds $+1$ to depth). Define the **exact minimum classical circuit depth** $D_{\mathrm{exact}}(R, C)$ as the smallest depth of a two-input classical circuit $C$ whose output $z = C(A)$ satisfies $x^T A x \equiv 2\,(z \cdot x) \pmod 4$ for all $x \in \mathcal{L}_A$, simultaneously across **all $2^s$ matrices** $A$ supported on the $R \times C$ grid.

Determine the asymptotic order of $D_{\rm exact}(N,N)$. As a separate finite target, decide whether $D_{\rm exact}(R,C)\ge\lceil\log_2 s\rceil$ for all $R,C\ge2$ with at least one dimension greater than two, or give a counterexample in that domain. These are unrestricted vector-output circuits with no promise of individual output dependence. One-dimensional grids are excluded.

## Results and scope after review

For fan-in two the Bravyi–Gosset–König theorem gives $\log_2 N/8=\log_2 n/16$ for sufficiently large $N$. That expression is about 1.246 at one million vertices and exceeds four only for $n>2^{64}$. This substitution does not establish that the sufficient-size condition holds at a million vertices.

Use the stronger baseline $\log_2 N/4$ from their Sec. 4.2 argument as pointed out in review. If depth is smaller, each output has backward cone smaller than $N^{1/4}$. Counting incidences leaves at most $N^{2+1/4-3/8}=o(N^2)$ vertices with forward cone above $N^{3/8}$. For each good vertex its forward cone meets at most $O(N^{1+3/8})$ of the side-$\sqrt N$ boxes. The probability of hitting a random path from the disjoint family is $O(N^{3/8-1/2})$. Both union bounds of Claims 6–7 still vanish, leaving their cycle contradiction intact. The standard parallel linear algebra upper bound is $O(\log^2 n)$.

For $2\times2$, $z_v=\neg d_v\land(e_{vu}\land e_{vw})$ uses both incident edges. This depth-two solution depends collectively on all eight inputs. Any **single** output depending on all $s$ inputs already forces $\lceil\log_2s\rceil$ by fan-in. These two dependency statements are different. The restricted-domain finite question above is a testable formulation, with no extra input-dependence premise attributed to the experimental authors.

## Motivation

For 3 by 3, a depth-five lower bound would be numerically above Willow’s reported 4.118 average effective CZ layers. A rigorous separation requires matching the success criterion, resource costs and averaging convention.

## Evaluation and reproduction

For asymptotic resolution give matching growth-order bounds, accounting for the strengthened baseline. For the finite question give a general lower proof or an exact verified shallower circuit. The script checks the small relation and the 2 by 2 formula over all inputs. A partial lower bound needs an independently replayable certificate or proof.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- S. Bravyi, D. Gosset, and R. König, *Quantum advantage with shallow circuits*, Science **362**, 308–311 (2018), https://doi.org/10.1126/science.aar3106, https://arxiv.org/abs/1704.00690 (2D HLF definition, Theorems 1 and 2).
- S. Kumar, E. Rosenberg, A. Grajales Dau, R. G. Cortiñas, D. Maslov, R. Oliver, et al. (Google Quantum AI and collaborators), *Quantum-classical separation in bounded-resource tasks arising from measurement contextuality*, Science **394**, 870–874 (2026), https://doi.org/10.1126/science.aec3042, https://arxiv.org/abs/2512.02284 (Fig. 4, main-text $\log_2(s)$ conjecture, and Supplement Eq. S45; experimental dataset https://doi.org/10.5281/zenodo.18059876).
- S. Zhang, J. Bao, Y. Sun, L. Li, H. Sun, and X. Zhang, *High-performance parallel classical scheme for simulating shallow quantum circuits* (2021), https://arxiv.org/abs/2103.00693.
- S. Bravyi, D. Gosset, R. König, and M. Tomamichel, *Quantum advantage with noisy shallow circuits*, Nature Physics **16**, 1040–1045 (2020), https://doi.org/10.1038/s41567-020-0948-z, https://arxiv.org/abs/1904.01502.
- Historical comparisons with QArena `hlfdepth` (upper bounds, https://qarena.ai/b/hlfdepth/) and `hlfdepthlb` (LRAT-certified lower bounds, https://qarena.ai/b/hlfdepthlb/), verified December 19, 2026: $2\times 2$ closed at $2$; $2\times 3 \in [3, 4]$; $2\times 4 \in [3, 7]$; $3\times 3 \in [3, 13]$.
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3693#issuecomment-7882871454).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
