# A logarithmic thermal mutual-information bound from the hopping rank alone

[PC-12342 · Sharp low-temperature power for mutual information across one spin-chain cut](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12342) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For any finite number-conserving free-fermion Hamiltonian with one-particle norm W and off-diagonal cut rank r, the Gibbs mutual information is at most a universal constant times $r[1+\log(1+\beta W)]$. This gives power zero up to logarithms for disordered nearest-neighbor XX chains, uniformly in length and cut.

Instead of estimating each matrix entry, group the Matsubara poles by scale. All resolvent powers up to order m on one scale share a cut space of dimension at most mr, so entropy can be bounded by singular-value summation without a volume factor.

The result covers quadratic number-conserving chains and does not control the general interacting worst case. The numerical example is a check of the proof ingredients.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Bernigau, Kastoryano and Eisert, Mutual information area laws for thermal free fermions](https://arxiv.org/abs/1301.5646)
- [Kuwahara, Alhambra and Anshu, Improved thermal area law](https://arxiv.org/abs/2007.11174)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
