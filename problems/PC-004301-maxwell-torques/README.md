# PC-4301 · Maxwell angular currents with sources

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4301) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The derivation includes electric and complementary currents, their average, the Lorentz force convention, and a dipole-center reallocation with a dissipative anisotropic oscillator model.

Run the [polynomial checks](verify.py) on a CPU using Python 3.12 and SymPy 1.14.

```sh
python3 -B verify.py
```

All reported residual tests are symbolic. The sample values illustrate nonzero terms and have no physical units assigned.

Text and data CC BY 4.0. Code Apache-2.0.
