# PC-1733 · A matched finite-size memory comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A connected $[[128,32,4]]$ quantum Tanner block from
a specified asymptotically good sequence and 16 independent $[[18,2,3]]$
toric blocks each store 32 logical signs for 84 noisy ticks followed by
one noisy destructive readout tick. Compare either all X or all Z signs.
The resource charge is **14,960 versus 36,720 qubit-ticks**, including
ancillas. The failure target is $10^{-3}$ over the full register in
each basis. Initial preparation of the encoded state is ideal.

|Noise $p$ per location|Primary decoder|Two-fault table, follow-up|
|---:|---|---|
|0.000001 and 0.000003|Both pass|Both pass|
|0.000010|Only toric passes|Both pass|
|0.000030|Neither passes|Only toric passes|
|0.000100|Neither passes|Neither passes|

The conclusions follow from integer counts and tail bounds. The
follow-up at $p=10^{-5}$ is a concrete example where Tanner saves space
and time at a common error target but has higher failure probability.
The primary test was specified first. The second decoder was chosen
after seeing the first result and has a larger classical table. The
comparison assumes direct connectivity and offline classical processing.
It provides no general claim of practical advantage, no online
fault-tolerance threshold and no universal gate benchmark.

* [Family, distance and schedule](tanner.md) with [explicit instance](tanner128.json)
* [Primary comparison protocol](benchmark.md) and [bounds and follow-up](comparison.md)
* [Selected AI records](trace/README.md) and [research log](log.md)

## Reproduce

Use Python 3.10+ on a remote CPU. The triple lower bound additionally
uses a C++17 compiler named c++ or configured via CXX. All Python
dependencies are standard library. In this directory run the following.

```sh
python3 -B verify_tanner128.py --check tanner128.json
python3 -B memory.py
python3 -B forward.py tanner128.json
python3 -B pairs.py
python3 -B pairs.py --forward
python3 -B triples.py
```

The recorded outputs in command order are [construction](tanner128.txt),
[backward primary](memory.txt), [forward primary](forward.txt),
[backward follow-up](pairs.txt), [forward follow-up](pairs_forward.txt)
and [projected triple exclusions](triples.txt). The primary backwards
report indexes counts by the error Pauli, while the other tables use
the readout basis. X error corresponds to Z readout and vice versa.
The triple step enumerates all triples of distinct nonempty detector
signatures in each of two projections per basis. Each projection gives
an independent valid bound.

## Context

[PC-1733](https://openrsi.foundation/openrsi-physics/commons/p/PC-001733/)
requires a uniform generating rule. See the [challenge #4552](https://github.com/OpenRSI-Foundation/physics-commons/issues/4552)
and [review #6263](https://github.com/OpenRSI-Foundation/physics-commons/issues/6263).
The asymptotic argument uses [Zhu, Lin, Zheng and Wang](https://arxiv.org/abs/2612.26879)
with a different group sequence. [Mian et al.](https://arxiv.org/abs/2608.12509)
provide related finite-size Tanner constructions. Their finite blocks
are outside this comparison. The basis of the claim is the explicit
two-address block and its own schedule and fault counts.
