# PC-3675 · Distance-seven planar unfolded CCZ distillation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3675) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

A nearest-neighbor construction with fixed data on a square array and a single layer of 889 noisy quarter-turns. The seven punctured blocks share output checks, so the stage produces CCZ directly. The circuit is deliberately large. The comparison uses the same CCZ output and final fault rate. The distance refers to the specified phase-biased model. For added general faults the guarantee requires very high bias.

Run with standard-library Python 3.12 in this directory.

```sh
python3 -B verify.py
python3 -B layout.py
python3 -B verify.py
```

[layout.py](layout.py) regenerates [round.json](round.json) deterministically. [verify.py](verify.py) reads the schedule independently of the generator, validates the geometry and checks, and computes the risk bounds using rational arithmetic. The file describes one repeated round. Initialization, acceptance, frame operations, rotations, readout and all rates are in [proof.md](proof.md). No graph embedding or additional quantum scheduling is required.

Text and data under CC BY 4.0. Code under Apache-2.0.
