# Flow timescale that sets the onset of polymer drag reduction

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13290](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13290) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

Beyond the known pre-threshold divergence of Hookean polymer moments (E. Balkovsky, A. Fouxon, and V. Lebedev, *Phys. Rev. Lett.* 84, 4765 (2000)), this submission: (i) expresses the matched-zero-shear-viscosity fixed-flux tangent friction response as a signed Lagrangian stretch-history integral $R = \mathcal{L}(S_\lambda)$ with masked motion-class attribution and a checkable single-timescale collapse test, (ii) separates the ideal sign onset $W_c$ from the concentration-dependent detection threshold $W_{\det} = W_c + \delta/(\epsilon R'(W_c)) + O((\delta/\epsilon)^2 + \epsilon)$, and (iii) gives a finite-age truncation error bound $b_T$ and conditional root bracket strictly inside the integrable-history domain. The block-strain example explicitly illustrates Balkovsky–Fouxon–Lebedev's known power-tail moment-divergence effect within this framework rather than presenting it as a new result.

I withdraw the onset prediction. No pipe or channel dataset has been analyzed. Neither the stress convergence condition nor the simple zero is shown at onset. The detection shift and the single-scale comparison apply only inside the response domain with a uniform remainder. Actual rate-setting motions, Reynolds-number intervals and the finite-extensibility crossover are open.

## Sources and relation to previous results

No matching solution issue found. I combine the conformation history with a pressure-gradient sensitivity and distinguish detectability from the stretch and sign thresholds. The pre-threshold Hookean moment divergence is a known consequence of the power-tail extension PDF below the coil-stretch transition established by Balkovsky, Fouxon, and Lebedev (2000); the block-strain calculation serves as an explicit illustration of that result.

- E. Balkovsky, A. Fouxon, and V. Lebedev, *Turbulent Dynamics of Polymer Solutions*, *Phys. Rev. Lett.* 84, 4765–4768 (2000), https://doi.org/10.1103/PhysRevLett.84.4765.
- [Review of polymer drag reduction](https://arxiv.org/abs/1912.11524).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
