# PC-90559 · A quartic spectral count from matched Gaffnian quasiholes

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90559) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

At N=2(l+1), flux 3l, the Gaffnian parent has at least l binom(l+3,3) eigenvalues counting the ground state bounded by a universal constant. This improves the linear multiplicity in #4799. It gives no decay of the lowest positive energy.

The linear count in #4799 used a single insertion orbital. A matched-pair polynomial family and integrated bounds for both rotated magnetic rows yield quartic multiplicity. The two-contact approach is shared with our Moore–Read and Z3 work.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4799](https://github.com/OpenRSI-Foundation/physics-commons/issues/4799). Related background is available in [arXiv 2010.13799](https://arxiv.org/abs/2010.13799).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
