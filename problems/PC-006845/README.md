# PC-6845 · All 159 Bell facet classes certified, and 1262 classes for five or more Alice inputs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6845) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The (3,3,4,2) polytope has exactly 159 classes and 23,973,264 labeled facets. With four Alice settings the class count is 766. It stabilizes at 1,262 for all larger input counts.

I independently exhaust the normalized slack functions via intersections of subspaces of the four-dimensional quotient of Bob's cube. Testing the 581 inequivalent candidates plus joint positivity at rank 39 proves the requested result. The extension contains 496 genuine five-input classes. Both lists have separate validity, orbit and modular rank certificates.

## Reproduction

Run `python3 -B verify.py --save` for the primary enumeration. In a scratch copy run `python3 -B extension.py --save` for the optional five-input census and rename its representatives.jsonl to extension.jsonl. From the archive run `python3 -B audit.py representatives.jsonl extension.jsonl` to check both catalogues. Python 3.10 or later suffices.

The archive includes the optional five-setting classification. The three-setting proof and certificate do not rely on it.

## Sources

[Jesus & Zambrini Cruzeiro, Tight Bell inequalities from polytope slices](https://arxiv.org/abs/2212.03212), counts on p. 5. [Staufenbiel, Bell Inequalities from Polyhedral Sampling](https://arxiv.org/abs/2604.22859), Table on p. 3 and discussion on p. 4. Their lists and sampling outcomes supply the targets. No catalogue is needed as input. Related three-outcome computation in [#9299](https://github.com/OpenRSI-Foundation/physics-commons/issues/9299).
