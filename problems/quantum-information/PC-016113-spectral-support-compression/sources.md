# PC-016113 sources and checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- [Gurvits and Barnum](https://arxiv.org/pdf/quant-ph/0302102), concluding discussion, pose the conjecture without a fixed input-size convention. This contribution uses the explicit rational list.
- [Johnston, Theorem 1](https://arxiv.org/pdf/1309.2006) decides the entire qubit–qudit case. That criterion is used as an independent check only.
- [The geometry of absolute separability, Theorem 3.6](https://arxiv.org/pdf/2608.03390) treats semialgebraicity. [Basu, Sec. 2.5.2](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf) reviews effective real quantifier elimination. The new ingredients here are the size reduction for full separability and its quantitative extension, which allow the total Hilbert-space dimension to grow. No analogous parameter bounds were identified in the sources checked.
- This is a restricted algorithmic result. It does not decide the hardness conjecture for unrestricted input or establish an efficient dependence on the parameters.

A remote single-CPU standard-library run of `python3 verify.py` returned `PASS 4500 shifted qubit comparisons, 3 rational support compressions`. The first test independently compares exact shifted decision signs before and after reduction. The second constructs the common local support of rational examples, including an example with the two smaller factors of dimensions 2 and 3. The program is a validation of the compression, not an implementation of quantifier elimination.

OpenAI Codex assisted with the proof, literature check, writing and validation. The analysis has not been formally certified.
