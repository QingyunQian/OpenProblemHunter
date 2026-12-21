# Asymptotic count advantage of parity routing over literal token routing on square grids for cubic graphs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

For every even $L\ge4$ put $n=L^2$. Draw G uniformly from simple labeled 3-regular graphs on n vertices. Use the open $L\times L$ grid with no spare vertices. Each optimization may freely choose its initial bijection from labels to sites, and any final permutation is allowed.

Let $P(G)$ be the minimum number of nearest-neighbor CNOT row additions from a singleton basis that expose $e_i+e_j$ as a row at some time for every edge of G and end with singleton rows. Let $W(G)$ be the minimum count in the literal routing model. One can swap two neighboring tokens at cost three, apply a two-CNOT expose-and-restore gadget for a required adjacent pair, or mark that pair during their three-CNOT swap at no additional cost (the first CNOT exposes its parity). These are the only operations, and all required pairs must be marked. What is the exact value of $\limsup_{L\ {\rm even}\to\infty}\mathbb E[W(G)/P(G)]$? This is a count question, with no depth objective.

## Best known result

Cao et al., Theorem 1.1, give the graphic parity floor $|E|+n-c(G)$, where c counts components. The odd-row balance still holds for permuted singleton outputs. On bounded-degree uniform expanders both counts are of order $n^{3/2}$. Across each central row or column cut the crossing graph contains a linear-size matching. Exposing each matching pair on one side puts its opposite singleton into the span of restrictions ever seen there. Only a crossing CNOT can enlarge this span, by at most one. Sum over the cuts. Conversely decompose a cubic graph into a constant number of matchings, route each matching to adjacent sites by row-column-row permutation routing in $O(L)$ parallel swap rounds, then expose the pairs. The remaining target concerns the constants. The all-pairs subdivided-star meeting time is already $\Theta(n^{3/2})$ by Proposition 4.4 of arXiv:1302.2787 and Corollary 2.2 of arXiv:1307.6029. It is excluded.

## Why it matters

A literal swap schedule and a general parity schedule can have the same scaling with very different cost per entangling gate. The ratio fixes the gate convention, layout freedom and ensemble.

## How an answer can be checked

Prove matching bounds on the specified expectation's limsup. Explicit simulations alone are upper bounds for the respective costs. Any finite optimality claim must include a circuit and a matching exhaustive certificate or lower bound for its own model. The small path and tree schedules are controls, not the target.

## Sources

- I. D. Kivlichan, J. McClean, N. Wiebe, C. Gidney, A. Aspuru-Guzik, G. K.-L. Chan, and R. Babbush, *Quantum Simulation of Electronic Structure with Linear Depth and Connectivity*, Phys. Rev. Lett. **120**, 110501 (2018), https://doi.org/10.1103/PhysRevLett.120.110501, https://arxiv.org/abs/1711.04789.
- A. Cowtan, S. Dilkes, R. Duncan, A. Krajenbrink, W. Simmons, and S. Sivarajah, *On the Qubit Routing Problem*, in *Proc. TQC 2019*, LIPIcs **135**, 5:1–5:32 (2019), https://doi.org/10.4230/LIPIcs.TQC.2019.5, https://arxiv.org/abs/1902.08091.
- A. M. Childs, E. Schoute, and C. M. Unsal, *Circuit Transformations for Quantum Architectures*, in *Proc. TQC 2019*, LIPIcs **135**, 3:1–3:24 (2019), https://doi.org/10.4230/LIPIcs.TQC.2019.3, https://arxiv.org/abs/1902.09102.
- B. Nash, V. Gheorghiu, and M. Mosca, *Quantum circuit optimizations for NISQ architectures*, Quantum Sci. Technol. **5**, 025010 (2020), https://doi.org/10.1088/2058-9565/ab79b1, https://arxiv.org/abs/1904.01972.
- B. O'Gorman, W. J. Huggins, E. G. Rieffel, and K. B. Whaley, *Generalized swap networks for near-term quantum computing* (2019), https://arxiv.org/abs/1905.05118.
- M. P. Harrigan et al., *Quantum approximate optimization of non-planar graph problems on a planar superconducting processor*, Nature Phys. **17**, 332–336 (2021), https://doi.org/10.1038/s41567-020-01105-y, https://arxiv.org/abs/2004.04197.
- V. Vandaele, S. Martiel, and T. Goubault de Brugière, *Phase polynomials synthesis algorithms for NISQ architectures and beyond*, Quantum Sci. Technol. **7**, 045027 (2022), https://doi.org/10.1088/2058-9565/ac5a0e, https://arxiv.org/abs/2104.00934.
- A. Bapat, A. M. Childs, A. V. Gorshkov, and E. Schoute, *Advantages and Limitations of Quantum Routing*, PRX Quantum **4**, 010313 (2023), https://doi.org/10.1103/PRXQuantum.4.010313, https://arxiv.org/abs/2206.01766.
- H. Zou, M. Treinish, K. Hartman, A. Ivrii, and J. Lishman, *LightSABRE: A Lightweight and Enhanced SABRE Algorithm* (2024), https://arxiv.org/abs/2409.08368.
- M. Stargalla and F. Wagner, *Optimized Qubit Routing for Commuting Gates via Integer Programming* (July 2025), https://arxiv.org/abs/2507.12199 (Section 3, Conjecture 3.12, Theorem 3.13).
- M. Richter, M. Granath, and A. F. Kockum, *Depth-optimal qubit routing with constraint programming* (December 2026), https://arxiv.org/abs/2612.24816.
- Live exact-verified finite-grid benchmark: QArena `croute` leaderboard (`cr64-grid8`: `1,603`; `cr256-grid16`: `12,228` vs LightSABRE `26,918`; `cr1024-grid32`: `113,706`, accessed December 19, 2026), https://qarena.ai/b/croute.
- [Acquaintance time](https://arxiv.org/abs/1302.2787), [tight upper bound](https://arxiv.org/abs/1307.6029), [graphic networks](https://arxiv.org/abs/2509.10070).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
