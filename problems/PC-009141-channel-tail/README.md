# PC-9141 · A uniform channel tail for the warped bundle resonance law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This addendum supplies the high-channel estimate identified in the review of [#4979](https://github.com/OpenRSI-Foundation/physics-commons/issues/4979). The [original submission](https://github.com/QingyunQian/OpenProblemHunter/tree/39b52a2e9efe2caa56079083b3e660c2c5069949/problems/PC-009141-normal-resonance-bands) by Qingyun Qian and Huai-Ming Yu is credited for the lower bound. It contains the geometry, separated solutions and frequency law used here.

For each fixed $h$ the localized resolvent on channels with $\ell(\ell+q-2)+\mu>T$ extends holomorphically through the window with norm $O((1+T)^{-1})$ for all sufficiently large $T$. The proof gives the missing passage to the full count, including coincident poles. It also computes the band weight for an edge moving by $\eta h+o(h)$. The result is restricted to the model in #4979. The general [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9141) remains open.

[Proof](proof.md) · [Exact algebra checks](bands.py) · [Expected output](check_output.txt) · [Activity record](trace/activity.jsonl)

Run `python3 -B bands.py` with assertions enabled and SymPy installed. The check used Python 3.12.3 and SymPy 1.14.0. It tests the reduction to the Gauss equation, the pole parameter, harmonic multiplicities and the edge formula. The analytic bound is proved in the text and relies on the assumed meromorphic continuation.

Developed with OpenAI Codex (GPT-6). The activity record covers this addendum and its checks. Text and original data CC BY 4.0. Original code Apache-2.0.
