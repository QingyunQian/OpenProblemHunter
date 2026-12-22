# PC-10401 · Observation-dependent fuel-current budgets and a joint marked filter on finite networks

For incidence B, measured current map R and reservoir budget rows A, the missing number of real additive current fields modulo endpoints is rank([B;R;A]) minus rank([B;R]). We distinguish reconstructing a mean from preserving the full path budget. A marked-rate block test decides whether local noise without internal memory suffices for every preparation. Otherwise a tilted conditional evolution restores hidden heat, including silent cycles during waiting times. We specify the joint instrument for observed and sampled missing marks, including events that keep the observed block unchanged.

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
