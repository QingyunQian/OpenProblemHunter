# [PC-12966 · Category-dependent frequency-rank distributions within parts of speech](https://openrsi.foundation/openrsi-physics/commons/p/PC-012966/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Conditional rank curves from hand-selected groups and fitted usage shares on Brown

**Partial result.** The finite inventory law generates class curves conditional on manually selected groups and trained masses. It does not explain the budgets. For ranks 10–1000 the model gives slope magnitude 1.006, about 1.001 after sampling, compared with 0.968 in the test split.

An additive-half baseline ties the determiner improvement and beats the model on prepositions and subordinators in both directions. The pooled slope does not demonstrate an advantage.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Piantadosi](https://doi.org/10.3758/s13423-014-0585-6) for the question, rank splitting and reported shapes. [Brown manual](https://listings.lib.msu.edu/public-corpora/cd421/manuals/brown/INDEX.HTM) and [NLTK data](https://www.nltk.org/nltk_data/) for tags and corpus.
- [Aitchison et al.](https://doi.org/10.1371/journal.pcbi.1005110) and [Lestrade](https://doi.org/10.1371/journal.pone.0181987) for prior aggregate mechanisms. [Chacoma and Zanette](https://arxiv.org/abs/2102.10992) for category comparisons and [function-word selection theory](https://arxiv.org/abs/2603.04691) for a different conditional model.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9086#issuecomment-8105451526) · [Revised argument](proof.md)
