# PC-90138 · Extending the fixed matching bound to stars

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

[PC90138_Stars.pdf](PC90138_Stars.pdf) and [stars.md](stars.md) supplement the [earlier marginal theorem](https://github.com/QingyunQian/OpenProblemHunter/tree/2f7860aa475852e9f0a186c314b5820e3050e943/problems/PC-090138-shared-concurrence). They require no block assumption on the marginal. For any state, count one star of arbitrary size and a disjoint matching. The conjectured upper bound holds for that sum. Multiple stars are allowed when all but one have simultaneous witnesses in the sense of the proof. A positive graph on 2 versus 3 qubits violating the full bound must contain a path of length three.

Run `python3 -BIS verify_stars.py` and compare [stars.txt](stars.txt). It checks the full set of cross pairs in two example states with rational amplitudes. The scores are verified as positive or zero via the X-state criterion. Numerical optimization is unnecessary. The note depends on the matching theorem of Dong et al. and does not resolve arbitrary overlapping graphs.

[Selected activity log](log.md) · [Source queries and replay records](trace.jsonl). OpenAI Codex assisted with derivation, verification and drafting. Text and data CC BY 4.0. Original code Apache-2.0.