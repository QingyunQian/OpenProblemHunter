# PC-2280 · Floor sensitivity in five nearby early-type galaxies

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

We withdraw the hypothetical six-of-24 survey and its unvalidated joint error budget. Instead we reanalyze the five early-type galaxies in Nguyen et al. (2018), §3, with later dynamical mass estimates and no X-ray selection. Conditional on the tabulated mass ranges, one to two of the five reach one million solar masses. Neither of the two lower stellar-mass hosts is forced to qualify at that floor. At 130000 solar masses four of five qualify, including one of the two lower-bin hosts. This count holds on the entire floor band (128000, 136000] even after widening all intervals by a factor of 1.25.

The lower-bin exclusion of zero disappears if one mass interval may fail, if we allow older model ranges, or if host proxies move between bins. The result is an exact finite-frame sensitivity analysis with arbitrary dark nuclei and stellar X-ray contamination. No population cutoff or simultaneous confidence level is inferred.

[Proof and sources](proof.md) · [Input table](frame.csv) · [Exact checks](check.py) · [Output](output.txt)

Run python3 -B check.py with assertions enabled. No external Python dependencies are needed. The old research log concerns a superseded survey design.

- [Nguyen et al. (2018), §3, Tables 4 and 6, §6.1](https://arxiv.org/pdf/1711.04314)
- [Nguyen et al. (2019), revised dynamical estimates](https://arxiv.org/abs/1901.05496)
- [Davis et al. (2020), NGC 404 molecular gas dynamics](https://arxiv.org/abs/2007.05536)
- [Greene, Strader and Ho, Table 4 and discussion of dynamical samples](https://arxiv.org/pdf/1911.09678)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
