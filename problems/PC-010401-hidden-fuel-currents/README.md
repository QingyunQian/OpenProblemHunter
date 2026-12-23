# Two coupled fuel cycles with an observed shared edge and exact heat filtering

The current count is a relative version of cycle-space reduction. The filtering machinery is established marked-chain theory. In a coupled network observing the shared edge reduces the extra real fuel count from two to one. A three-jump bridge has a nondegenerate heat distribution even after observing this edge.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

The current count is a relative version of cycle-space reduction. The filtering machinery is established marked-chain theory. In a coupled network observing the shared edge reduces the extra real fuel count from two to one. A three-jump bridge has a nondegenerate heat distribution even after observing this edge.

Partial finite-network result with specified thermodynamic edge data and endpoints. A physical-space derivation for a driven suspension remains open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. An exact three-state calculation checks steady currents, a hidden-cycle obstruction, and different second cumulants from a mean-matched Poisson replacement. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-10401](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10401)
- [Thermodynamics of active matter with internal degrees of freedom](https://www.nature.com/articles/s42005-026-02662-z)
- [Macroscopic Stochastic Thermodynamics](https://arxiv.org/abs/2307.12406)
- [Coarse-grained entropy production](https://doi.org/10.1088/1367-2630/ab29c0)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

### Additional sources for the revision

[Rao and Esposito](https://arxiv.org/pdf/1709.01951) · [Hillston et al.](https://eudl.eu/doi/10.4108/icst.valuetools.2013.254408) · [Teza, Stella and GrandPre](https://arxiv.org/pdf/2512.11974v1)
