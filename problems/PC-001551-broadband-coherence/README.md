# Shaping spatial and modal degrees of freedom of incoherent optical sources

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1551](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1551) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** — sharp spectral power versus accuracy frontier and causal delay-line synthesis proved **only** for an equal-radiance incoherent source with covariance $s(\omega) I_d$, a target space of the same dimension $d$, and ideal frequency-independent mode converters.

For this equal-radiance source class, the normalized output covariance cap $R \le I/\tau$ is the maximum brightness theorem (`arXiv:2608.12578`, *Maximum brightness theorem for waves*) specialized to equal input powers, yielding the optimal trace-distance frontier and inverse power law at every transmitted power. Complementary delays and programmable contraction meshes approximate the frontier uniformly over a finite band, including changes of rank, with an explicit error bound. For a general non-white source covariance (unequal input brightnesses) or differing input/output dimensions, the reachable set and frontier differ and remain open.

The mode class includes independent azimuthal populations and polarization blocks. The pointwise optimum is approached uniformly by a single causal network for Lipschitz targets. The model uses ideal passive components and includes an allowance for measured implementation error.

## Sources and relation to previous results

No earlier solution found for the card. The passive eigenvalue constraint and programmable coherence control are prior results. My #2995 concerns coherent focal transformations. Here the input statistics, sharp error frontier and causal broadband synthesis are different.

[Maximum brightness theorem](https://arxiv.org/abs/2608.12578), [two-mode optical synthesis](https://arxiv.org/abs/2601.09802), [thermal polarization control](https://arxiv.org/abs/2301.12301) and [incoherent structured light](https://arxiv.org/abs/2606.07991).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result on PC-1551 (equal-radiance source $s(\omega)I_d$, equal target dimension $d$, and ideal frequency-independent mode converters; the general non-white source covariance case remains open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
