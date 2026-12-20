# PC-90492 · Six-to-one adaptive bilocal Clifford purification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90492) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

**Maximum acceptance is 74214119408/78750984375 at exactly 99/100 fidelity.** Start the [low and high circuits](gates.json) with probabilities 100027/518525 and 418498/518525 respectively. Conditions and conventions are given in the [proof](proof.md).

## Independent checks

Run on a compute server with C++17 and Python 3 in a copy of this directory. Assertions must remain enabled. No optimizer, imported coding library or network is needed.

```sh
g++ -std=c++17 -O3 -fopenmp dual.cpp -o dual
OMP_NUM_THREADS=6 ./dual
python3 -B replay.py
```

[dual.cpp](dual.cpp) does a self-contained exhaustive check of the upper supporting inequality. It reads no other files. [replay.py](replay.py) compiles [low.txt](low.txt) and [high.txt](high.txt) to [gates.json](gates.json), evaluates all input labels exactly and also checks the reported supporting line against [frontier.csv](frontier.csv). Expected outputs are in [dual.txt](dual.txt) and [replay.txt](replay.txt).

## Reproduce discovery

```sh
g++ -std=c++17 -O3 frontier.cpp -o frontier
./frontier
python3 -B replay.py
```

[frontier.cpp](frontier.cpp) rebuilds both compact trees and the upper frontier, overwriting their copies. The expected [output](check_output.txt) includes wrapper timestamps and compiler version. The [second build](rerun.txt) compared the generated files byte for byte.

Text and data are CC BY 4.0. Code is Apache-2.0.
