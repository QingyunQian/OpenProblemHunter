# PC-90534 · Uniform variational gap for nonscalar patches on the diamond AKLT torus

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90534) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For every fixed size bound, take arbitrary separated connected patches such that each outside neighbor touches its patch just once. Arbitrary complex operators on each patch with zero rotational average, summed over all these patches and applied to the valence bond state, have a uniform positive Rayleigh lower bound. This includes genuine two-spin operators on induced matchings. We do not prove a full spectral gap.

Qingyun Qian also proposed this question. We extend the one-site work of #4857 using its trail saving credited there to Chandler. The new estimate treats arbitrary separated patches with distinct exterior endpoints and no scalar component.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4857](https://github.com/OpenRSI-Foundation/physics-commons/issues/4857). Related background is available in [arXiv 2010.03137](https://arxiv.org/abs/2010.03137).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
