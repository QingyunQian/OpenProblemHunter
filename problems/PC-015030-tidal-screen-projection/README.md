# Gauge-invariant finite-amplitude tidal observables near binary merger

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-15030](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15030) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

In both the Newtonian limit (homogeneous fluid sphere, $`\lambda = R^5/2`$) and fully relativistic static tidally perturbed $n=1$ TOV polytropes at compactnesses $C = 0.15$ ($`\lambda_{\mathrm{Hinderer}} = 4285.37`$) and $C = 0.18$ ($`\lambda_{\mathrm{Hinderer}} = 2132.77`$), evaluating the 4D electric Weyl curvature on proper-distance screens with areal-radius labelling and fitting to the relativistic Schwarzschild $A/B$ columns matches Hinderer's $\lambda$ across all four shell pairs (relative error $2.3\times 10^{-7}$ to $3.2\times 10^{-5}$, third-shell residual $\le 4.0\times 10^{-7}$, $`\max r^2|R_{\mu\nu}| \le 7.1\times 10^{-8}`$, perturbed Schwarzschild BH $`k_2 = 0`$ recovered as $-5.5\times 10^{-7}$ with third-shell residual $`1.7\times 10^{-9}`$), while naive Newtonian columns suffer $`324\%`$–$`1902\%`$ bias on the same data. I also quantify the drift under an extra radial term and exhibit contamination invisible to the third shell.

This remains a **partial result** for static calibration; nonstatic and nonlinear contributions in an actual binary merger remain unbounded without more input. No numerical-relativity dataset was used.

## Sources and relation to previous results

No prior solution issue found. The new step is to calibrate transported angular curvature on proper-distance screens, with an explicit growing-mode nulling operation.

[Tidal response](https://arxiv.org/abs/2604.08679), [Hinderer](https://arxiv.org/abs/0711.2420), [relativistic Love numbers](https://arxiv.org/abs/0906.1366), [horizon comparison](https://arxiv.org/abs/2106.02595).

[Yip and Leung, Newtonian tidal Love numbers](https://arxiv.org/abs/1709.02469).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
