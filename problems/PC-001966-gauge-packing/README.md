# PC-1966 · Physical SU(3) registers with a subextensive overhead

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1966) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Cube counts, parity and geometry](verify.py) · [Rank and unrank](packing.py) · [Packing results](packing.txt)

Run on a CPU with Python 3.12 and NumPy 2.4.3.

```sh
python3 -B verify.py
python3 -B packing.py
```

The resource estimates are circuit constructions and upper bounds. The scripts exercise the counting, seam compatibility, parity and layout arguments. They do not compile a full fault-tolerant lattice simulation.

Text and data CC BY 4.0. Code Apache-2.0.
