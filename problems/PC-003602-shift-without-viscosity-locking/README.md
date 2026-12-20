# PC-3602 · An unchanged spherical shift with a nonzero disorder correction to isotropic Hall viscosity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

At filling 4/3 we obtain a gapped two-component example with shift 2 and a positive viscosity correction. In units of hbar times one filled-level density the correction is 0.1287927233 times the squared dimensionless modulation amplitude to leading order. It survives averaging direction and phase. A sphere flux count still measures the shift. A single shear coefficient therefore cannot in general recover the orbital spin.

Counterexample to universal locking under the stated broad phase assumptions. One component is strictly projected and the filled component permits Landau-level mixing. The quenched ensemble consists of bounded random-phase stripes with uniformly random orientation. No claim for every disorder law or for a single projected Laughlin fluid. The clean gapped fractional phase is an input.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Rational bounds on the coefficient and a sphere sequence, plus independent oscillator Kubo calculations at three truncations with SciPy. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-3602](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3602)
- [Read and Rezayi on Hall viscosity and orbital spin](https://arxiv.org/abs/1008.0210)
- [Higher Landau levels](https://arxiv.org/abs/1912.10904)
- [Burmistrov et al. on disordered viscosity](https://arxiv.org/abs/1901.03561)
- [Fractional Hall hierarchies](https://arxiv.org/abs/1601.01697)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
