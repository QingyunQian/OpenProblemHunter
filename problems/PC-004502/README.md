# PC-4502 · Bare logical protection at zero temperature and a logarithmic inverse-temperature bound

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4502) · partial result

For arbitrary sufficiently weak fixed-range perturbations, both unmodified decoded Paulis have band drift at most $|t|e^{-\Omega(w_k)}$ and band contrast $2-o(1)$. A recursion on prescribed bare defects also gives exponentially long small symmetric-norm drift for $\beta\ge 8\log(M+2)$ for the local baths specified in the proof. Here $M$ counts checks and $w_k$ is the polynomial witness scale.

The full closed-system endpoint and a positive-temperature wedge. I use Hayden's spectral stability theorem for its energy estimate, then bound the original decoder directly on low-energy eigenvectors.

The result leaves fixed positive temperatures open. Centered KMS contrast is proved when the band splitting is thermally unresolved. The drift proof specifies a local form comparison or strictly local jumps, without assuming that arbitrary frequency filters remain local.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and a small Python/NumPy regression. Run `python3 verify.py`. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Hayden, arXiv:2611.21749](https://arxiv.org/pdf/2611.21749), especially Definition 5.6, Proposition 5.7, Sections 6 and 7, and the form estimate of Theorem 7.5(IV).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
