# PC-15097 · Entanglement depth in two-Pauli transmission and a finite reduction for capacity witnesses

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15097) · partial result

For the symmetric logarithmic derivative transition test, the exact maximum over product base vectors at every block length is $(1-2p)^2$, with unrestricted perpendicular direction. In the open interval of interest a shortest strict witness cannot have a single separate qubit in its base. If some witness has base entanglement depth at most $d$, there is one of length less than $3d(8/(9p))^d$. In a subspace code with entanglement infidelity at most $\epsilon$ on every logical two-plane, even a single depth-$d$ codeword forces $\epsilon\ge(9p/8)^d/16$. A product codeword forces $\epsilon\ge p/2$.

These are obstructions to proving positivity beyond the known lower endpoint by simple input families. The finite reduction concerns a necessary transition test for positive quantum capacity. The code bounds apply directly to isometric encoders and arbitrary decoders under the stated uniform accuracy condition.

Here $p$ is the probability of each of X and Z. The unrestricted threshold bracket $[(2-\sqrt 2)/4,1/6]$ remains unchanged. The cutoff grows with entanglement depth. No restriction on that depth is present in the original question.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and verification. The exact examples use Python standard-library fractions on a single CPU core. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons issue under either problem number. I use the current stronger threshold benchmark rather than the original forty-qubit value. Goel's Hexagon manuscript introduces the transition test and removes a factor for depolarizing noise. The present proofs treat the anisotropic two-Pauli case, the finite depth reduction and physical code bounds.

[Goel, Hexagon 2612.01781v1](https://hexagonmath.org/pdf/2612.01781v1), [Ahmed et al., Table I](https://arxiv.org/pdf/2612.35474), [Yu's manuscript](https://zenodo.org/records/25136214), [Chen et al.](https://arxiv.org/abs/1310.3530), [Bravyi et al.](https://arxiv.org/abs/2405.01332). Further finite-block references are in the materials.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
