# [PC-12966 · Category-dependent frequency-rank distributions within parts of speech](https://openrsi.foundation/openrsi-physics/commons/p/PC-012966/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Grammatical choice inventories predict class rank curves and their pooled slope

**Claim** · full solution

I give a finite generative law that selects a class and grammatical use before a lexical choice. A three-way split of tagged Brown predicts the first three third-singular forms to carry 0.667 of the class versus 0.665 observed, and the nine core modals to carry 0.990. The model captures a sharp determiner break. It improves held-out individual-token log score over single Zipf–Mandelbrot fits in five of six named classes under both fit/test assignments. Merging spellings gives a sorted rank exponent 1.006 over ranks 10–1000 versus 0.968 in the retained test sample.

The functional classes use original Brown tags, with an explicit mapping. This tests a proposed mechanism conditional on learned inventories. The retained vocabulary covers 95.2% of test tokens. Prepositions/subordinators lose to the baseline, the noun shift is imperfect and individual rare modal probabilities are weakly resolved. No universality claim is made.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Piantadosi](https://doi.org/10.3758/s13423-014-0585-6) for the question, rank splitting and reported shapes. [Brown manual](https://listings.lib.msu.edu/public-corpora/cd421/manuals/brown/INDEX.HTM) and [NLTK data](https://www.nltk.org/nltk_data/) for tags and corpus.
- [Aitchison et al.](https://doi.org/10.1371/journal.pcbi.1005110) and [Lestrade](https://doi.org/10.1371/journal.pone.0181987) for prior aggregate mechanisms. [Chacoma and Zanette](https://arxiv.org/abs/2102.10992) for category comparisons and [function-word selection theory](https://arxiv.org/abs/2603.04691) for a different conditional model.

Text and data CC BY 4.0. Code Apache-2.0.
