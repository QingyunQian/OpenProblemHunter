# A geometric threshold for collapse of two stationary spacetime branches

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-15255](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15255) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** (stationary phenomenological construction) — a beacon-grid clock-gradient threshold with weak-field matching and an explicit multi-branch Brownian localization law.

Coordinate independence holds **only relative to an externally specified physical beacon grid** (as proved by our bare isometry-class argument, two unmarked geometries alone cannot detect a pure spatial translation). Moreover, loss of coherence and dynamical localization come from a **postulated** stochastic collapse law whose $`8\pi\ell_P^2`$ prefactor and order-one Planck threshold normalization are **chosen as inputs** to make the e-fold time match $`\hbar/E_\Delta`$, rather than derived from spacetime geometry.

**Comparison with Penrose and Diósi–Tilloy (`arXiv:2111.04604`):** Our stationary clock-gradient functional $`\int_B |c^2 d\log N_i - c^2 d\log N_j|_h^2\, dV_h`$ is the stationary relativistic form of Penrose's measure of Killing-vector ambiguity as the volume integral of the squared difference of local accelerations (Penrose, *Gen. Rel. Grav.* **28**, 581 (1996); summarized in Diósi, [`arXiv:2111.04604`](https://arxiv.org/abs/2111.04604), Sec. II), and the collapse model specializes Diósi's stochastic gravity-related collapse law with the unique prefactor $1/2$ fixed by Tilloy and Diósi ([`arXiv:2111.04604`](https://arxiv.org/abs/2111.04604), Secs. III–IV). What is new here is the explicit beacon-grid pullback formulation with quantitative $L^2$ weak-field & registration error control $`(2A\eta+\eta^2)/(8\pi G)`$, the bare isometry-class translation obstruction, and the explicit multi-branch normalized Brownian likelihood-ratio law with Born-weight localization and misclassification tail $`\Phi(-\sqrt{2\mathcal{D}_{ij}})`$.

## Sources and relation to previous results

No earlier issue found for PC-15255. The Newtonian field-difference functional and stochastic localization are prior ideas. Here I combine a physically registered stationary comparison, an identification obstruction and explicit multi-branch posterior dynamics.

[Diósi on the conjectured rate](https://arxiv.org/abs/2111.04604), [collapse effectiveness](https://arxiv.org/abs/2406.18494) and [post-Newtonian collapse model](https://arxiv.org/abs/2605.12172).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result (stationary phenomenological construction) on PC-15255: beacon-grid registered clock-gradient threshold (coordinate independent only relative to the external grid), weak-field error control, and postulated stochastic collapse law matching Penrose (*Gen. Rel. Grav.* 28, 581 (1996)) and Diósi–Tilloy (`arXiv:2111.04604`). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
