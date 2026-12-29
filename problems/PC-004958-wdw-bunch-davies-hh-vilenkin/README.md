# PC-4958 · Conditional cap selection and a two-moment test of tunneling versus no-boundary states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4958) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11987#issuecomment-8174146027) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-004958-wdw-bunch-davies-hh-vilenkin)

**Partial result.** At the same leading Gaussian and with common analytic continuation in the de Sitter single-mode hierarchy, the outgoing and expanding no-boundary coefficients coincide through first order if the complex quartic and quadratic corrections remain finite at the subdominant cap. Bounded branch modulus alone allows imaginary constants that alter finite-clock correlators. On every open expanding-clock interval the variance determines one complex combination, and the fourth cumulant fixes the remaining ambiguity.

Conditional comparison in the reduced Wheeler–DeWitt equation, with the fixed-clock flat limit for the selected coefficients. This leaves selection by a full tunneling path integral, coupled perturbations and uniform endpoint control unresolved.

## Revision

Theorem 5 uses an explicit extra assumption on the complex shape, separately from the outgoing condition. The new observable test gives a counterexample to modulus-based selection and a converse using two moments.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B phase.py
python3 -B verify_all.py
```

[Output](verification_output.txt). The phase test checks branch invisibility and variance degeneracy. The prior nine suites remain auxiliary single-model checks. Their PDE sampling cannot select cap data.

## Sources

[Chataignier, Kiefer and Moniz, Sec. 4.7](https://arxiv.org/abs/2306.14948) and [Chataignier and Krämer](https://arxiv.org/abs/2011.06426) for the single-mode hierarchy and flat solution. [Vilenkin and Yamada, Sec. 2](https://arxiv.org/abs/1808.02032) for the Gaussian boundary problem. Complex coefficient regularity below is an additional hypothesis.
