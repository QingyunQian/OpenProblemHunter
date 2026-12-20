# PC-5276 · A finite-array two-hole Laughlin braid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5276) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Run `python3 -B verify.py` for both pin arrangements and the transport scan. Run `python3 -B budget.py` for [gap and coherence budgets](budget.txt), and `python3 -B band.py` for the [size and latitude study](pilot.txt). Use Python 3.12, NumPy 2.4 and SciPy 1.17. The design requires a programmable analog resonator network. See the explicit distinction between geometric phase, total phase and the frozen reference in the [solution](proof.md).

Text and data under CC BY 4.0. Code under Apache-2.0.
