# [PC-7262 · Sharp variation bound for the smooth complex Hobby–Rice multiplier](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7262)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The sharp infimum is 1 + πn, even for exponentials of real polynomials

**Full solution.** Every complex integrable n-tuple admits an exactly annihilating multiplier $`h=e^{iP}`$ with P a real polynomial and variation less than $`n\pi+\epsilon`$ for every positive epsilon. The endpoint is not universally attained. A second-order perturbation restores surjectivity before smoothing the real zeros of a polynomial phase.

The universal infimum is sharp but is not a universally admissible endpoint. The proof works for integrable complex functions. The symbolic check is illustrative only.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with SymPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

O. Lazarev and E. H. Lieb, https://arxiv.org/abs/1205.5059, for smooth annihilation.

V. Rutherfoord, https://arxiv.org/abs/1212.5759, for a quantitative extension.

F. Frick and M. Superdock, https://arxiv.org/abs/1906.04417, Theorem 1.2 and Sec. 6, for the upper bound 1 + 2πn and the strict lower examples. I use the same lower obstruction. The new step here is the sharp upper infimum.

Text and data CC BY 4.0. Code Apache-2.0.
