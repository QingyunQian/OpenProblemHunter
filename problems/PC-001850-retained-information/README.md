# Defining metastable amorphous states in finite-dimensional supercooled liquids

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1850](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1850) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** — scale-resolved retained-information multiplicity $N_{\mathrm{eff}}(\Lambda; t, T)$ with exact scale increments, spatial boundary control, global and intensive per-block two-sided bounds, and a soluble multi-domain calibration. At fixed $(t, T)$, taking $|\Lambda|\to\infty$ is governed by the proven **two-sided** intensive bound $H(Z\mid C)/|\Lambda| - \text{deficit} \le s_{\mathrm{ret}} \le H(Z\mid C)/|\Lambda| + \Delta/|\Lambda|$ (without a general strict inequality $s_{\mathrm{ret}}(t,T) < s_c$, since extensive residual information $\Delta$ can push $s_{\mathrm{ret}} > s_c$); equality $s_{\mathrm{ret}} \to s_c$ is **conditional** on the separated-timescale regime $t/\tau_{\mathrm{vib}}\to\infty$ ($\Delta/|\Lambda|\to 0$) and $t/\tau_{\mathrm{esc}}\to 0$.

Exact scale increments, a spatial boundary estimate, and both global and intensive per-block two-sided decoding/mixing bounds specify when $\log N_{\mathrm{eff}}/|\Lambda|$ matches the mean-field configurational entropy conditionally. The soluble multi-domain calibration demonstrates both continuous scale dependence when $\Delta = 0$ ($s_{\mathrm{ret}} = \log 2 - h_2(q_{2t}) < \log 2$ at fixed $p,t>0$, with $N_{\mathrm{eff}}\to 2^n$ requiring $npt\to 0$ up to logs) and how an extra slow internal binary label creates extensive $\Delta$ with $s_{\mathrm{ret}} > \log 2$.

## Sources and relation to previous results

No prior solution issue found. Predictive information and information-based entropy estimates are established. My contribution is a scale-controlled multiplicity with finite decoding, residual-dependence and escape bounds.

[Glass transition theory](https://arxiv.org/abs/1011.2578), [configurational entropy perspective](https://arxiv.org/abs/1902.07679), [predictive information](https://arxiv.org/abs/physics/0007070), [glassy information measures](https://arxiv.org/abs/2402.05081) and [two-dimensional simulations](https://arxiv.org/abs/2507.03590).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result on PC-1850: operational scale-dependent retained-information multiplicity, intensive per-block and global decoding/mixing bounds for conditional matching to configurational entropy $s_c$, and explicit scale-dependent calibration. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
