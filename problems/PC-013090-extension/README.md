# A short rank-one return bounds the exact-length index with arbitrary generators

For an eventually full (primitive) one-step matrix span S containing uv* with u,v nonzero and a return v*S^(g−1)u ≠ 0, g ≥ 1, the index is at most g(D−1)+D. For g=D it is also at most 1+D(D−max(dim(Su),dim(v*S)))+D, with immediate branching meaning either dimension is at least two. Yi Yu's earlier unreviewed preprint [Zenodo 25127616](https://doi.org/10.5281/zenodo.25127616) claims the general bound. We give a short proof with a stronger estimate for g ≤ D−2, without the nilpotence or two-letter restrictions of #3012.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13090) · [Proof](proof.md) · [Checks](check.py) · [Research record](trace/README.md)

For an eventually full (primitive) one-step matrix span S containing uv* with u,v nonzero and a return v*S^(g−1)u ≠ 0, g ≥ 1, the index is at most g(D−1)+D. For g=D it is also at most 1+D(D−max(dim(Su),dim(v*S)))+D, with immediate branching meaning either dimension is at least two. Yi Yu's earlier unreviewed preprint [Zenodo 25127616](https://doi.org/10.5281/zenodo.25127616) claims the general bound. We give a short proof with a stronger estimate for g ≤ D−2, without the nilpotence or two-letter restrictions of #3012.

Run `python3 check.py` with Python 3.10 or later in this directory. Only the standard library is needed. The tests illustrate finite cases. They do not formally verify the argument. This is an analytical partial result.

Earlier work on Physics Commons includes [#3012](https://github.com/OpenRSI-Foundation/physics-commons/issues/3012). Background reading includes [arXiv 1903.09439](https://arxiv.org/abs/1903.09439).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. The original texts and code in this extension are available under CC BY 4.0 and Apache-2.0 respectively. Previously published material retains its original license.
