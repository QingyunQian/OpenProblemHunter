# PC-2114 · Two uses cost one Bell pair

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

A nonunitary channel with one input qubit and one output qubit per party disproves the universal implication in [PC-2114](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2114). Bob measures a switch. One setting returns Alice's input undisturbed. The other sends its computational-basis measurement result to Bob. The unused output is reset to zero.

If $C_n$ denotes the infimum of the resource entanglement of formation in bits for exact one-round NLQC of $n$ parallel copies, then

$$
C_1=h_2(2-\sqrt2)=0.9786600843\ldots,\qquad C_{2m}=m,\qquad \lim_{n\to\infty} C_n/n=1/2 .
$$

Here $h_2$ is binary entropy and $m\ge1$. A single-use lower bound $\lambda=3/4$ would require at least $3/2$ ebits for two copies under the proposed implication. A joint protocol uses just one Bell pair.

## Proofs

The [short counterexample](proof.md) suffices to refute the universal implication. The [complete note](PC2114.pdf) and [TeX source](PC2114.tex) also give the sharp costs and a uniform noisy-channel lower bound.

| Pages | Result |
| --- | --- |
| 1–3 | A lower bound for every pure component of every resource ensemble and a matching qutrit-message protocol |
| 4 | Two-copy protocol for all four switch settings, including the phase correction before discarding a measured input |
| 5 | A separate many-copy converse giving the exact cost for even lengths and the regularized cost |
| 6–7 | A sufficient condition for linear repetition and a quantitative bound for arbitrary single-use noise independent of the number of copies |

The example leaves the exact costs at odd lengths above one undetermined. No optimal noise modulus or counterexample for unitary channels is asserted. [An earlier note](https://github.com/QingyunQian/OpenProblemHunter/blob/91badaa142e19224843f71dc66933e29b853786a/problems/PC-002114-noisy-parallel-correlation/proof.md) gives a different example, erasure routing, for which the two-probe bound is exactly additive.

## Verification

Use Python 3.10 or later. The checks have no third-party dependencies.

~~~sh
sha256sum -c SHA256SUMS
python3 -BIS single_audit.py
python3 -BIS channel_audit.py
~~~

The [one-copy audit](single_audit.py) uses the exact basis $1,r,u,ru$ where $r^2=1-2r$ and $u^2=2r$. It verifies the support measurement by orthogonality. The [two-copy audit](channel_audit.py) accumulates integer amplitudes for each discarded environment record, multiplies by the conjugate amplitude from the other side of each matrix unit and divides by the common squared normalization. Both check all input matrix units, including coherences across switch values. Each faulty correction in the negative controls produces exactly two mismatches. See the [recorded output](checks.txt). These tests support the constructions. The lower bounds are analytic. To build the note, run `tectonic PC2114.tex`.

## Formal target and suggested repair

The [registered theorem](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-002114/tests/verifier/lean/Challenge.lean#L99) fixes the affirmative direction of the universal question. The example uses dimension two on all four systems, $n=2$ and $\lambda=3/4$. The model permits a single simultaneous exchange with finite local channels. A revised target could accept a proof of either side, with the direction specified in the submission, or explicitly request a proof of a violating channel. No Lean proof or official checker verdict is claimed.

## Sources and provenance

- [May, §9.2](https://arxiv.org/pdf/2605.02840#page=97) poses the general repetition question.
- [Cleve and May, Definition 14 and Corollary 16](https://arxiv.org/pdf/2602.00255) give the controllable-correlation setting.
- [Hasegawa and May, Definition 8 and Theorem 11](https://arxiv.org/pdf/2611.23378#page=10) give the Choi-state comparison.
- [Winter, Lemma 2](https://arxiv.org/pdf/1507.07775#page=2) supplies the conditional entropy continuity bound.

OpenAI GPT-6 via Codex assisted with derivation, checks, programming and writing. See the [selected work log](log.md). Text and data are licensed under CC BY 4.0 and original code under Apache-2.0.
