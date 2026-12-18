# PC-1821 · What independent disturbance controls can exclude

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

This is a **partial, strictly conditional result**: the unrestricted causal-memory obstruction of Section 1 restates a known barrier (see e.g. [Montina (2012)](https://arxiv.org/abs/1108.5138), *Phys. Rev. Lett.* **108**, 160501, where a four-state classical stochastic model with memory and one-bit invasive updating reproduces qubit Leggett–Garg violations). The new contribution is the exact shared-baseline necessary-and-sufficient interval test (2)–(3) under meter law (1) and same-run flip caps, together with the sharp strength-dependent minority threshold peaking at $(\sqrt{13}-3)/16$. Because no existing experiment supplies independent physical justification for meter law (1) and same-run flip caps, positive closure remains conditional and establishing those constraints physically remains open. No experimental claim is made.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The checker constructs the least-disturbing alternative tables at 202 preparation-strength combinations and checks 1,296 discrete transport problems by enumeration. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
