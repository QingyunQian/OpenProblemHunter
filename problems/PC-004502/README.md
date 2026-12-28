# PC-4502 · Bare logical band protection and conditional thermal drift for Gibbs-preserving baths

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4502)

**Partial result.** Both decoded Paulis retain the low-energy band drift and contrast estimates for weak finite-range perturbations. For $\beta\ge8\log(M+2)$ the thermal drift estimate requires the stated KMS form comparison or strictly local bounded-range jumps with Gibbs preservation and contraction in the symmetric KMS norm for the perturbed Hamiltonian.

The thermal estimate is conditional on the generator. Existence of a nontrivial strictly local Gibbs-preserving bath for generic noncommuting perturbations remains open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and a small Python/NumPy regression. Run `python3 verify.py`. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Hayden, arXiv:2611.21749](https://arxiv.org/pdf/2611.21749), especially Definition 5.6, Proposition 5.7, Sections 6 and 7, and the form estimate of Theorem 7.5(IV).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10809#issuecomment-8142781749) · [Revised argument](proof.md)
