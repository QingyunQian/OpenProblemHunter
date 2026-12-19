# PC-3541 · Two spin-flip-pair atoms in a translation-ergodic frustrated Ising system

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3541) · [Pinned statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/95f58999b1ead74c479e5d8ab19e7bd1d5e588a0/data/commons/p/177.json) · [Proof](submission/proof.md)

A connected, finite-range zero-field Ising model on $\mathbb Z^2$ has a translation- and finite-change-covariant metastate with exactly two equiprobable atoms at inverse temperature one. Each atom is the symmetric mixture of a different spin-flip pair, and the joint law of the disorder and a draw is translation ergodic.

The bond law is correlated and the triangle cancellation is tuned at one temperature. Independent Edwards–Anderson disorder and a prescribed periodic boundary protocol remain open.

## Verification

Exact triangle sums, reweighting of example marginals and a rational Peierls majorant. The problem uses expert review. These finite diagnostics supplement the proof.

Run from this directory with Python 3.10 or newer and assertions enabled.

```sh
python3 -I submission/check.py > replay.txt
diff -u check_output.txt replay.txt
```

[Recorded output](check_output.txt) · [Work log](log.md)

## Sources

[Newman, Read and Stein, Definitions 3.1–3.2 and §IV](https://arxiv.org/pdf/2204.10345#page=9), [Read, §IV C](https://arxiv.org/pdf/2406.13071#page=22), [Titov’s related construction](https://github.com/DTitovAI/physics-commons-research/blob/c6ddf4122842da1af093fa086c655fa8c6f3c2c7/pc-3540-two-characters/proof.md).
