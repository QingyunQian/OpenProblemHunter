# PC-4505 · Research and verification notes

19 December 2026. Times below are UTC, to the minute, from draft file times and the remote replay clock. This document is a retrospective work log. It does not constitute a complete timestamped AI session export.

## Scope and related work

* A preliminary AI-assisted screen suggested a spin coupled at one site and an initially restricted error distribution. This left open whether protection would persist with extensive error channels and a full thermal syndrome ensemble. The proofs here use neither the one-site restriction nor the truncated ensemble.
* Read the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4505) and [primary preprint](https://arxiv.org/pdf/2611.21749v1), especially §§1.2 and 5 and the discussion of microscopic baths. Checked the explicit safe-space identities and the inverse-temperature condition against pp. 48–49 using PDF text extraction. Proposition 5.7 is an external theorem used as stated. We did not audit its entire proof or run a formal verifier.
* Checked the [Commons index](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/95f58999b1ead74c479e5d8ab19e7bd1d5e588a0/data/commons_contributions.json), open and closed issues and comments with both problem-number formats, and related work on welded memories and reservoirs with memory. No earlier PC-4505 solution was located. [Issue 2682](https://github.com/OpenRSI-Foundation/physics-commons/issues/2682) treats a distinct stability problem. [Issue 3233](https://github.com/OpenRSI-Foundation/physics-commons/issues/3233) concerns a different question about detailed balance and a noiseless qubit. Neither is used as a theorem.

## Development and checks

* The first route used isolated error components so that the logical frame could be fixed independently in each residual sector. This led to B. Its restrictions motivated the second route, in which the contacts resolve energy differences and give an invariant product reference state. This led to A.
* 10:49. Draft of A. Using the small Gibbs weight of bad **inputs** alone would miss transitions from good inputs into the bad subspace. Bare-energy conservation also bounds the bad **output** part. Orthogonality of centered bath factors gives linear scaling in the number of contacts in the squared norm.
* 10:51. Draft of B. A bounded XX chain yields a square-root band edge and an integrable power law. The optional exponential example uses two positive-energy chains to synthesize a Gaussian spectral measure on the full line. Its internal energy scales grow along the chains. A comparison with a severed first bond gives an explicit revival test.
* 10:54. Small-code diagnostic. An assertion in the first test caught an interchange of the high and low Pauli bit blocks in the chosen logical representatives. Corrected the representatives to X on the first triple and Z on the first site of each triple. Verified commutation with every stabilizer and mutual anticommutation.
* 10:57. Remote replay with CPython 3.12.3 using `python3 -I submission/check.py`. All 256 syndromes and 6,912 Pauli moves were checked. There were 294 allowed raising moves in B. The A diagnostic used the ground sector alone as a conservative safe space and checked detailed balance and the squared-commutator inequality using rational arithmetic. See [full output](check_output.txt). The finite chain checks are moment identities, not late-time estimates.
* Final review added the two-strength, size-independent backflow test for A and checked that the signed contact components sum to every physical single-qubit Pauli. The issue and source searches were refreshed before release.

The preliminary screen and review used GPT-6.3 Astra (low and high effort respectively, per supplied metadata). Codex assisted with source comparisons, mathematical development, drafting and tests. The preliminary private materials and cross-problem session are excluded from this public record.
