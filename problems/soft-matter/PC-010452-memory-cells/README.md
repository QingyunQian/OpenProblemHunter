# PC-10452 · Where a trained solid records a shear amplitude

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010452/)

In the quenched mesoscopic model, a small endpoint set controls the onset of additional yielding. Return failures form a wider, anisotropic map. Cyclic and random drives preferentially revisit common cells while selecting different individual sets.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` with Python 3 and GNU g++ supporting C++17. It compiles [cells.cpp](cells.cpp) in a temporary directory and checks 432 landscapes, each with three training protocols. The reference run used about 63 CPU seconds. To retain the masks separately, use `g++ -O3 -ffp-contract=off -std=c++17 cells.cpp -o cells`, `./cells > masks.txt`, then `python3 verify.py masks.txt`. The optional argument to `cells` is the number of landscapes per case, default 72. Use the default for the table. Hashes can vary across math libraries and standard library shuffle implementations.

## References

- [Kumar et al., Phys. Rev. E 112, 035411, QMEP readout and question](https://blog.espci.fr/spatinet/files/2026/02/Kumar_PRE_2025.pdf)
- [Kumar et al., J. Chem. Phys., preparation and disorder](https://blog.espci.fr/spatinet/files/2022/11/Kumar_JCP_2022.pdf)
- [Mungan et al., bounded random loading](https://arxiv.org/pdf/2409.17096)
- [Training and memory in a randomly driven fractal gel](https://arxiv.org/abs/2609.40010)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
