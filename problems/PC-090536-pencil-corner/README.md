# PC-90536 · A two-slice pencil raises the generic asymptotic subrank coefficient to 1 + cube root of 2

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** For $rs\le n-2$ and $m=n-r-s\ge2$ with positive integer $r,s$, I prove $\widetilde Q(T)\ge(2m(m-1))^{1/3}+(rs)^{2/3}$. The leading coefficient of $n^{2/3}$ is at least $1+\sqrt[3]{2}$, and a specified parameter choice improves the entire previous bound family for every $n\ge37$.

The baseline in [#3858](https://github.com/OpenRSI-Foundation/physics-commons/issues/3858) was improved to leading constant 2 by Qingyun Qian and Huai-Ming Yu in [#4705](https://github.com/OpenRSI-Foundation/physics-commons/issues/4705). This result keeps a regular pencil next to the corner and converts it to a tight tensor by losing one column.

The exponent has not changed. Equality with the flattening bound remains open.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90536) · [Proof](submission/proof.md) · [Program](submission/pencil.py) · [Recorded output](check_output.txt) · [Research record](log.md)

From this directory run `python3 -B submission/pencil.py` with assertions enabled. The program uses Python 3.10 or later and only the standard library.

### Sources

Proposal [#3858](https://github.com/OpenRSI-Foundation/physics-commons/issues/3858) · Predecessor [#4705](https://github.com/OpenRSI-Foundation/physics-commons/issues/4705) and its [argument](https://github.com/QingyunQian/OpenProblemHunter/tree/479efedcd68b9f4b35a1011a1f03acf663f79a66/problems/PC-090536-generic-corner-degeneration) · [Strassen tight-support theorem, Theorem 1.1.31](https://arxiv.org/pdf/1609.07476#page=12).

Developed with OpenAI Codex (GPT-6). Original text and data CC BY 4.0. Original code Apache-2.0.
