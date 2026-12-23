# PC-9646 · From constant success to a high-probability subexponential floor for linear-mode BosonSampling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** For $X=|\Omega|p_U(S)$ I obtain $\|\log X-E\log X\|_r\le C\sqrt m\,r^3$ for $r\ge2$. For bounded $m/n$ this gives $X\ge\exp[-C'\sqrt m\log^3(2/\delta)]$ except on a set of probability below $\delta$. Replacing the exponent by $O(\log(m/\delta))$ remains open.

[Read the argument](submission/proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9646) · [Research log](log.md)

Run `python3 submission/check.py` from this directory with Python 3.12, NumPy 2.5 and SciPy 1.18 available. See [recorded output](check_output.txt). The analytic scope and remaining questions are stated in the proof. Checks are illustrative unless specified otherwise. No laboratory data are claimed.

Developed with OpenAI Codex (GPT-6) for literature search, derivation, drafting and computation. Text and data CC BY 4.0, code Apache-2.0.
