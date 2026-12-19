# PC-11056 · No unique quadruple under the explicit timelike Killing-field definition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11056) · [Pinned statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/95f58999b1ead74c479e5d8ab19e7bd1d5e588a0/data/commons/p/552.json) · [Proof](submission/proof.md)

Under the stated Killing-field and product-topology conditions, every realizable Bartnik quadruple has continuum many mutually nonisometric vacuum extensions with the same entire exterior initial data. Their spacetime boundaries have strictly different timelike diameters.

The classification allows incomplete Killing flow. If a complete real action, maximality or equivalence of stationary coefficient data is intended, the argument does not settle that stronger Bartnik question.

## Verification

Rational spot checks of flat exterior causal slopes and illustrative diameter bounds. The general argument is geometric. The problem uses expert review. These finite diagnostics supplement the proof.

Run from this directory with Python 3.10 or newer and assertions enabled.

```sh
python3 -I submission/check.py > replay.txt
diff -u check_output.txt replay.txt
```

[Recorded output](check_output.txt) · [Work log](log.md)

## Sources

[Anderson §5](https://arxiv.org/pdf/1903.03822#page=12), [An Eq. (1.6)](https://arxiv.org/pdf/1807.00372#page=2), [Ellithy Definitions 2.1 and 2.4](https://arxiv.org/pdf/2509.03478#page=9), [Chruściel on completeness and maximality](https://arxiv.org/abs/gr-qc/9304029).
