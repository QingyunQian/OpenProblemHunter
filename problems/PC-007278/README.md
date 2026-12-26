# PC-7278 · Exhaustion of the 80 Bell facet classes and stabilization at 115

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7278) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The (4,3,3,2) list is complete. I obtain 80 inequivalent facets and 9,960,696 labeled facets. With five or more Alice inputs there are exactly 115 classes.

Quotienting Bob's deterministic cube by its affine functions leaves four dimensions. The addition map on the supported perturbations must have nullity one, allowing at most five active inputs. An exact enumeration followed by the original tight-rank test gives 4 of the 80 classes with a strictly positive minimum slack on some Bob assignments. Dropping that case would give an incorrect classification.

## Reproduction

Using Python 3.10 or later, run `python3 -B verify.py --save` to regenerate representatives.jsonl and compare stdout to trace/check.txt. Change just the first constant M in the line defining M, A to 5 in a scratch copy, rerun with --save, compare to trace/extension.txt and rename that second representatives file to extension.jsonl. Independently run `python3 -B audit.py representatives.jsonl extension.jsonl` with both catalogues in the same folder. The longer run is optional for the problem asked.

There is no supplied checker. Independent modular rank and orbit checks certify the representatives. The upper bound uses the exhaustive rational search and the support argument. The same quotient method is used for the companion four-outcome problem PC-6845.

## Sources

[Jesus & Zambrini Cruzeiro, Tight Bell inequalities from polytope slices](https://arxiv.org/abs/2212.03212), counts on p. 5. [Staufenbiel, Bell Inequalities from Polyhedral Sampling](https://arxiv.org/abs/2604.22859), Table on p. 3 and discussion on p. 4. Their lists and sampling outcomes supply the targets. No catalogue is needed as input.
