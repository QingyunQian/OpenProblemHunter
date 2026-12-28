# Work log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

28 December 2026 UTC. I used GPT-6 in Codex for research, analysis, writing, coding and review in one session. Tests were run on a remote CPU.

The starting point was [§§2–3 of the earlier proof](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-90445/proof.md), in particular the width calculation for a degree interval. I compared it with Lemma 4.7 of [the encoder paper](https://arxiv.org/abs/2612.26879v1). The first result allows intermediate losses of dimension and arbitrary reorientations. The second tests common spaces on a family with the identity quotient and a single repeated operator per instance. Its quotient is cyclic. The final support estimate uses the expanding quotient in the application to the actual line construction.

The numerical checks are finite tests separate from the proofs. For the cut example the dynamic program permits loss at each step and minimizes over monomial families, with free choice of the next family of given size. For the product example the check expands the group coefficients exactly before changing basis. For the adder it computes the paired reductions and upward inclusions of the compressed arithmetic and applies the original operator to check the answer.
