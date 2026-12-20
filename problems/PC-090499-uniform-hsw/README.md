# PC-90499 · Deterministic HSW construction for the average PGM criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90499) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The [proof](proof.md) is self-contained apart from standard results cited there. It gives an asymptotic deterministic construction for every fixed promised instance. No practical gate-count claim is intended.

Run the [finite checks](verify.py) on a CPU with Python 3.12 and NumPy 2.4.3.

```sh
python3 -B verify.py
```

The numerical example uses genuinely noncommuting letter states. The finite field, moment and rate checks use integers and exact rational arithmetic. These checks exercise individual lemmas and do not simulate the asymptotic family at the large block lengths of the proof.

Text and data CC BY 4.0. Code Apache-2.0.
