# PC-6303 · Kagome current loops and an invertible neutron measurement

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6303) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Derivation](proof.md) gives the moment region, assumptions on orientation populations, a quantitative stacking test and four same-parity reflections. The intensity convention follows the primary neutron analysis for comparison. The inferred loop scale is conditional on the tentative signal, a specified form factor, normalization and long-range order.

Run `python3 -B verify.py` with Python 3.12, NumPy and SymPy. The [script](verify.py) checks the polygon amplitudes by independent area integration, searches a small reflection set and verifies the four selected transforms and the odd-channel identity symbolically. No experimental data files are redistributed.

Text and data under CC BY 4.0. Code under Apache-2.0.
