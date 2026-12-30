# PC-2149 · A loading bound and a wrong-way threshold for broadband canal induction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can inner-ear induction explain the frequency and threshold of RF disorientation in songbirds?](https://openrsi.foundation/openrsi-physics/commons/p/PC-002149/)

**Partial result**

For a passive endolymph loop feeding voltage-rectifying hair cells, the predicted disruption threshold is nonincreasing with frequency for every choice of the circuit parameters. A six-loop, one-hour Eurasian blackcap benchmark gives unit-signal thresholds of 104, 99 and 90 nT rms in three 10 MHz bands centered at 80, 145 and 240 MHz. Even the favorable single-cell readout misses the first band and predicts the wrong ordering for the other two.

This rejects a specified tissue-scale induction model. The electrical parameters use avian proxies, and the RF spectra are idealized. The threshold is a decision criterion, not a behavioral measurement or a universal exclusion of active or frequency-selective transduction.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002149/)

[Blackcap upper bands](https://pmc.ncbi.nlm.nih.gov/articles/PMC10334787/), [75–85 MHz exposure summary](https://www.stralsakerhetsmyndigheten.se/contentassets/ae4a86baad6d4237a76194ac842520cb/202412-recent-research-on-emf-and-health-risk.pdf), [ring model and RF rectification discussion](https://arxiv.org/pdf/2602.23485), [avian vestibular cell measurements](https://pubmed.ncbi.nlm.nih.gov/9325360/), [model endolymph conductivity](https://www.nature.com/articles/s43856-024-00667-9.pdf).
