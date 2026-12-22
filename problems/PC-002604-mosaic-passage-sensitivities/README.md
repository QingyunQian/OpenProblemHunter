# PC-2604 · Relaxation sensitivities in a specified stochastic mosaic model

For a cooperative mosaic with both boundary and elastic facilitation, one-source passage histories determine both the bulk persistence and a pair of complementary control coefficients for its relaxation time. In the simulated cooling protocol the activation share of the local log-time slope falls from 0.578 to 0.468. Integrated over the colder interval, activation adds 2.378 and propagation 2.561 to log time. Both control the slowdown in this example. We prove why bulk time data alone cannot identify the split. A separate sensitivity term is needed if the shape of the passage law changes.

Partial model calculation for uniform spontaneous seeding, permanent facilitation and a fixed positive edge law. The physical inputs have not been determined independently in a glass former.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Standard-library first-passage simulations with independent forward seeds, derivative checks, larger lattice, elastic-channel removal and interaction-range sensitivity. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-2604](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2604)
- [Biroli and Bouchaud, RFOT and facilitation](https://arxiv.org/abs/2208.05866)
- [Ozawa and Biroli, elastic facilitation](https://arxiv.org/abs/2209.08861)
- [Herrero and Berthier, direct propagation measurements](https://arxiv.org/html/2310.16935v2)
- [Scalliet, Guiselin and Berthier, relaxation in swap-equilibrated liquids](https://arxiv.org/abs/2207.00491)
- [Nucleation and growth context](https://pmc.ncbi.nlm.nih.gov/articles/PMC5448886/)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

### Additional sources for the revision

[Aizenman and Jung](https://alea.impa.br/articles/v3/03-12.pdf) · [Fibich and Gibori](https://www.math.tau.ac.il/~fibich/Manuscripts/ABM_OR10.pdf)
