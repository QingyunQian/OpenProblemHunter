# PC-14100 · An erasure code with jointly readable area entropies and covariant linearized evolution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For the vacuum and wave packets of a massive scalar, one positive joint measurement encodes noncommuting area responses in cut entropies with an invertible calibration. An outer physical layer corrects any single known qubit erasure. A time-independent Hamiltonian gives a covariant continuum metric with the full sourced linearized Einstein tensor, including all boosted slice constraints. The proof controls the singular diagonal of the dressing and gives a low-noise limit.

An engineered existence result. Spin-two response and the flat background are inputs to a nonlocal encoding. There is no derivation of the force law from error correction alone, complementary recovery across metric cuts, dynamical radiation sector, or claim about nonlinear gravity. Covariance is in the limit on smooth packets.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Exact rational checks of the stress tensor, linearized Ricci and Einstein tensors, 60 boosts and spatial reconstructions, joint effect positivity and erasure conditions. A floating-point test inverts binary entropies. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-14100](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14100)
- [Carroll and Cao, bulk entanglement gravity](https://arxiv.org/abs/1712.02803)
- [Cao, from codes to gravity](https://arxiv.org/abs/2112.00199)
- [State-dependent geometries from magic-enriched quantum codes](https://arxiv.org/abs/2603.13475)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
