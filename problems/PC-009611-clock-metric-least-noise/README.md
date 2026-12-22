# PC-9611 · A fixed-mass rigid-clock instrument with positive lapse and a least-noise limit

A dynamical scalar lapse on a rigid clock congruence gives a diffeomorphism-covariant realization. Each finite step defines a normalized completely positive hybrid instrument. For any positive precision matrix, including mode mixing, the excess decoherence over the softened gravitational kernel is a positive square. A joint weak-field and short-step limit gives the Newton potential and the matched Diósi–Penrose generator. The finite-cycle covariance includes the state-dependent mass variance. A two-mode test distinguishes it from the eigenvalue-conditioned variance.

Restricted fixed-mass model on physical rigid-clock slices. Instantaneous elliptic response and Schrödinger evolution persist at finite c. The relativistic propagation problem remains open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Direct two-dimensional integration of Gaussian record amplitudes for three precision matrices, with independent checks of the square identity and complex channel multiplier. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-9611](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9611)
- [Tilloy and Diósi, Newtonian least decoherence](https://arxiv.org/abs/1706.01856)
- [Covariant path integrals for hybrid gravity](https://arxiv.org/abs/2302.07283)
- [Metric fluctuations in postquantum gravity](https://arxiv.org/abs/2605.05375)
- [Limits on Lorentz-invariant noise](https://blog.marcsperzel.com/papers/html/dp-preferred-time.html)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

### Additional sources for the revision

[Discussion](https://arxiv.org/pdf/1706.01856) · [Section 4](https://arxiv.org/pdf/2501.18486) · [Spatial kernel](https://arxiv.org/pdf/2203.01982) · [Scalar model](https://arxiv.org/pdf/2401.05514) · [Hybrid scalar clock](https://arxiv.org/pdf/2512.19346)
